"""Stage 5 - functional annotation (Ensembl VEP REST API).

One batched POST per <=200 variants returns gene, consequence, HGVS, MANE
transcript, gnomAD frequencies and ClinVar significance - no separate adapter per
database is needed for the MVP. Results are cached in SQLite so re-runs are
offline, fast and reproducible.

Important for interpretation: VEP describes the *molecular* consequence of a
variant. It does NOT give pharmacogenomic function. rs4244285 (CYP2C19*2) is
annotated as synonymous by VEP, yet it creates a cryptic splice site and is a
no-function allele. PGx function always comes from the allele definitions
(stage 6), never from VEP.
"""
from __future__ import annotations

import hashlib
import json
import sqlite3
import time
from pathlib import Path
from typing import Protocol

import pysam
import requests
from pydantic import BaseModel, Field

VEP_URL = "https://rest.ensembl.org/vep/homo_sapiens/region"
VEP_PARAMS = {"canonical": 1, "mane": 1, "hgvs": 1, "variant_class": 1,
              "af_gnomadg": 1, "af_gnomade": 1, "pick": 1}
BATCH = 200


class Variant(BaseModel):
    chrom: str
    pos: int
    ref: str
    alt: str
    gt: str
    gene_region: str | None = None
    pgx_position: bool = False

    @property
    def vep_input(self) -> str:
        return f"{self.chrom.removeprefix('chr')} {self.pos} . {self.ref} {self.alt} . . ."

    @property
    def key(self) -> str:
        return f"{self.chrom}:{self.pos}:{self.ref}:{self.alt}"


class Annotation(BaseModel):
    key: str
    rsid: str | None = None
    gene: str | None = None
    consequence: str | None = None
    impact: str | None = None
    hgvsc: str | None = None
    hgvsp: str | None = None
    mane_select: str | None = None
    gnomad_genomes_af: float | None = None
    clinvar: str | None = None
    pharmgkb_ids: list[str] = Field(default_factory=list)
    pubmed_count: int = 0
    error: str | None = None


class AnnotationProvider(Protocol):
    name: str

    def annotate(self, variants: list[Variant]) -> dict[str, Annotation]: ...


class Cache:
    def __init__(self, path: Path):
        path.parent.mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(str(path))
        self.db.execute("CREATE TABLE IF NOT EXISTS vep (k TEXT PRIMARY KEY, v TEXT)")

    @staticmethod
    def _k(v: Variant) -> str:
        p = json.dumps(VEP_PARAMS, sort_keys=True)
        return hashlib.sha256(f"{v.vep_input}|{p}".encode()).hexdigest()

    def get(self, v: Variant):
        row = self.db.execute("SELECT v FROM vep WHERE k=?", (self._k(v),)).fetchone()
        return json.loads(row[0]) if row else None

    def put(self, v: Variant, raw: dict) -> None:
        self.db.execute("INSERT OR REPLACE INTO vep VALUES (?, ?)", (self._k(v), json.dumps(raw)))
        self.db.commit()


class EnsemblVEP:
    name = "Ensembl VEP REST"

    def __init__(self, cache: Cache, session: requests.Session | None = None, retries: int = 4):
        self.cache, self.retries = cache, retries
        self.http = session or requests.Session()
        self.calls = 0

    def _post(self, inputs: list[str]) -> list[dict]:
        for attempt in range(self.retries):
            r = self.http.post(VEP_URL, params=VEP_PARAMS, json={"variants": inputs}, timeout=120,
                               headers={"Content-Type": "application/json",
                                        "Accept": "application/json"})
            self.calls += 1
            if r.status_code == 429:                                   # rate limited
                time.sleep(float(r.headers.get("Retry-After", 2 ** attempt)))
                continue
            if r.status_code >= 500 and attempt < self.retries - 1:   # transient server error
                time.sleep(2 ** attempt)
                continue
            r.raise_for_status()
            return r.json()
        raise RuntimeError("VEP request failed after retries")

    def annotate(self, variants: list[Variant]) -> dict[str, Annotation]:
        out: dict[str, Annotation] = {}
        todo = []
        for v in variants:
            raw = self.cache.get(v)
            if raw is not None:
                out[v.key] = parse_vep(v, raw)
            else:
                todo.append(v)
        for i in range(0, len(todo), BATCH):
            chunk = todo[i:i + BATCH]
            try:
                results = self._post([v.vep_input for v in chunk])
            except Exception as exc:                       # record failure, keep going
                for v in chunk:
                    out[v.key] = Annotation(key=v.key, error=f"VEP unavailable: {exc}")
                continue
            by_input = {r.get("input"): r for r in results}
            for v in chunk:
                raw = by_input.get(v.vep_input)
                if raw is None:
                    out[v.key] = Annotation(key=v.key, error="VEP returned no result")
                    continue
                self.cache.put(v, raw)
                out[v.key] = parse_vep(v, raw)
        return out


def parse_vep(v: Variant, raw: dict) -> Annotation:
    a = Annotation(key=v.key, consequence=raw.get("most_severe_consequence"))
    tcs = raw.get("transcript_consequences") or []
    if tcs:
        t = tcs[0]                                   # pick=1 -> one (MANE/canonical first)
        a.gene, a.impact = t.get("gene_symbol"), t.get("impact")
        a.hgvsc, a.hgvsp, a.mane_select = t.get("hgvsc"), t.get("hgvsp"), t.get("mane_select")
    for cv in raw.get("colocated_variants") or []:
        if str(cv.get("id", "")).startswith("rs"):
            a.rsid = a.rsid or cv["id"]
            freqs = (cv.get("frequencies") or {})
            alt_key = next((k for k in freqs if k == v.alt or k == v.alt[1:] or
                            (len(v.alt) < len(v.ref) and k == "-")), None)
            if alt_key:
                a.gnomad_genomes_af = freqs[alt_key].get("gnomadg")
            a.clinvar = cv.get("clin_sig_allele") or (",".join(cv.get("clin_sig", [])) or None)
            a.pharmgkb_ids = (cv.get("var_synonyms") or {}).get("PharmGKB", [])
            a.pubmed_count = len(cv.get("pubmed") or [])
    return a


def collect_variants(qc_vcf: str | Path, sample: str, gene_regions: dict,
                     pgx_positions: set[tuple[str, int]]) -> list[Variant]:
    """PASS, non-reference genotypes inside the target gene regions."""
    out = []
    with pysam.VariantFile(str(qc_vcf)) as vcf:
        for gene, r in gene_regions["genes"].items():
            for rec in vcf.fetch(r["chrom"], r["padded_start"] - 1, r["padded_end"]):
                if rec.info.get("QC_STATUS") != "PASS":
                    continue
                gt = rec.samples[sample].get("GT")
                if not gt or not any(a and a > 0 for a in gt):
                    continue
                out.append(Variant(chrom=rec.chrom, pos=rec.pos, ref=rec.ref or "", alt=(rec.alts or ("",))[0],
                                   gt="/".join(map(str, gt)), gene_region=gene,
                                   pgx_position=(rec.chrom, rec.pos) in pgx_positions))
    return out
