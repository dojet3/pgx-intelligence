"""Stage 0 - reference data.

1. Resolve GRCh38 coordinates of the target genes from the Ensembl REST API
   (POST /lookup/symbol, one batched call) and cache them with the Ensembl
   release, so every coordinate in the pipeline has a traceable source.
2. Extract only the PGx regions of a remote, tabix-indexed VCF (e.g. GIAB HG001)
   with an HTTP range query: no multi-GB WGS download is needed.
"""
from __future__ import annotations

import json
import os
import time
from pathlib import Path

import pysam
import requests
import yaml

ENSEMBL = "https://rest.ensembl.org"
HEADERS = {"Content-Type": "application/json", "Accept": "application/json"}


def _post(endpoint: str, payload: dict, retries: int = 4) -> dict:
    """POST with exponential backoff; honours Ensembl's Retry-After on HTTP 429."""
    for attempt in range(retries):
        r = requests.post(f"{ENSEMBL}{endpoint}", headers=HEADERS, json=payload, timeout=60)
        if r.status_code == 429:
            time.sleep(float(r.headers.get("Retry-After", 2 ** attempt)))
            continue
        if r.status_code >= 500 and attempt < retries - 1:
            time.sleep(2 ** attempt)
            continue
        r.raise_for_status()
        return r.json()
    raise RuntimeError(f"Ensembl {endpoint} failed after {retries} attempts")


def resolve_gene_regions(genes_yaml: Path, cache: Path) -> dict:
    cfg = yaml.safe_load(genes_yaml.read_text())
    symbols = [g["symbol"] for g in cfg["genes"]]
    flank = int(cfg.get("flank_bp", 0))

    data = _post("/lookup/symbol/homo_sapiens", {"symbols": symbols})
    release = requests.get(f"{ENSEMBL}/info/data", headers=HEADERS, timeout=30).json()

    regions = {}
    for sym in symbols:
        g = data.get(sym)
        if not g:
            raise ValueError(f"Ensembl returned no record for {sym}")
        if g.get("assembly_name") != cfg["genome_build"]:
            raise ValueError(f"{sym}: assembly {g.get('assembly_name')} != {cfg['genome_build']}")
        regions[sym] = {
            "ensembl_id": g["id"],
            "chrom": f"chr{g['seq_region_name']}",
            "start": g["start"],               # 1-based, inclusive
            "end": g["end"],
            "strand": g["strand"],
            "padded_start": max(1, g["start"] - flank),
            "padded_end": g["end"] + flank,
        }
    out = {"source": "Ensembl REST /lookup/symbol",
           "ensembl_release": release.get("releases"),
           "assembly": cfg["genome_build"], "flank_bp": flank, "genes": regions}
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(out, indent=2))
    return out


def write_bed(regions: dict, bed_path: Path) -> Path:
    """BED is 0-based half-open, so start - 1."""
    lines = [f"{r['chrom']}\t{r['padded_start'] - 1}\t{r['padded_end']}\t{sym}"
             for sym, r in sorted(regions["genes"].items(),
                                  key=lambda kv: (kv[1]["chrom"], kv[1]["padded_start"]))]
    bed_path.write_text("\n".join(lines) + "\n")
    return bed_path


def _remote(url: str) -> pysam.VariantFile:
    """Open a remote VCF with its index cached under data/cache/ (htslib would
    otherwise drop the downloaded .tbi into the current working directory)."""
    cache = Path(__file__).resolve().parents[2] / "data/cache/remote_index"
    cache.mkdir(parents=True, exist_ok=True)
    idx = cache / (url.rsplit("/", 1)[-1] + ".tbi")
    if not idx.exists():
        r = requests.get(url + ".tbi", timeout=300,
                         verify=os.environ.get("CURL_CA_BUNDLE") or True)
        r.raise_for_status()
        idx.write_bytes(r.content)
    return pysam.VariantFile(url, index_filename=str(idx))


def extract_regions(vcf_url: str, regions: dict, out_vcf: Path, sample: str | None = None) -> Path:
    """Range-query a remote indexed VCF and write a bgzipped, indexed local subset.

    `vcf_url` may contain `{chrom}` for call sets split per chromosome (1000 Genomes).
    `sample` keeps a single sample from a multi-sample (joint-called) VCF.
    """
    out_vcf.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_vcf.with_suffix("")                      # .vcf, compressed below
    first = next(iter(regions["genes"].values()))
    template = _remote(vcf_url.format(chrom=first["chrom"]))
    if sample:
        template.subset_samples([sample])
    contig_order = {c: i for i, c in enumerate(template.header.contigs)}
    # sort by the header's contig order (chr2 < chr10), not alphabetically - tabix requires it
    ordered = sorted(regions["genes"].values(),
                     key=lambda r: (contig_order[r["chrom"]], r["padded_start"]))
    with pysam.VariantFile(str(tmp), "w", header=template.header) as dst:
        for r in ordered:
            src = _remote(vcf_url.format(chrom=r["chrom"]))
            if sample:
                src.subset_samples([sample])
            for rec in src.fetch(r["chrom"], r["padded_start"] - 1, r["padded_end"]):
                dst.write(rec)
            src.close()
    template.close()
    pysam.tabix_compress(str(tmp), str(out_vcf), force=True)
    pysam.tabix_index(str(out_vcf), preset="vcf", force=True)
    tmp.unlink()
    return out_vcf
