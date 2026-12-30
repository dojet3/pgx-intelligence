"""Stage 0 - reference data.

1. Resolve GRCh38 coordinates of the target genes from the Ensembl REST API
   (POST /lookup/symbol, one batched call) and cache them with the Ensembl
   release, so every coordinate in the pipeline has a traceable source.
2. Extract only the PGx regions of a remote, tabix-indexed VCF (e.g. GIAB HG001)
   with an HTTP range query: no multi-GB WGS download is needed.
"""
from __future__ import annotations

import contextlib
import json
import os
import time
from pathlib import Path

import pysam
import requests
import yaml

ALLELES = Path(__file__).resolve().parents[2] / "data/references/pharmcat/alleles"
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


def _defining_spans(alleles: Path, symbol: str, chrom: str, build: str) -> list[tuple[int, int]]:
    """Every position the allele definitions use for this gene.

    A region built from the gene's bounds alone can miss these: CYP2C19 *17 sits 636 bp before the
    gene start and VKORC1 rs9923231 388 bp past the end. The current 2 kb flank happens to cover
    both, which is luck rather than a guarantee - widen a gene, change a flank or add a gene whose
    definitions reach further, and a defining position silently falls outside the targets. Taking
    the union makes the coverage a property of the definitions themselves.
    """
    translation = alleles / f"{symbol}_translation.json"
    if not translation.exists():
        raise ValueError(f"{symbol}: no allele definitions at {translation.name}; a region built "
                         "from the gene bounds alone could miss a defining position")
    body = json.loads(translation.read_text())
    declared = body.get("genomeBuild")
    # PharmCAT declares a patch level ("GRCh38.p14"); the patch does not move these coordinates,
    # so compare the assembly and let the patch differ.
    if declared is not None and declared.split(".p")[0] != build.split(".p")[0]:
        raise ValueError(f"{symbol}: definitions are on {declared}, not {build}")
    variants = body.get("variants") or []
    if not variants:
        raise ValueError(f"{symbol}: the translation file lists no defining positions")
    spans = []
    for v in variants:
        position, ref = v.get("position"), v.get("ref") or ""
        if not isinstance(position, int) or position < 1:
            raise ValueError(f"{symbol}: a defining variant has position {position!r}")
        if v.get("chromosome") not in (None, chrom):
            raise ValueError(f"{symbol}: a defining variant is on {v['chromosome']}, not {chrom}")
        # an indel's REF spans several bases, and all of them must be inside the region
        spans.append((position, position + max(len(ref), 1) - 1))
    return spans


def resolve_gene_regions(genes_yaml: Path, cache: Path, alleles: Path = ALLELES,
                         release: int | None = None) -> dict:
    """Resolve each gene's target region from Ensembl, cached with its provenance.

    `release` pins the Ensembl release: gene coordinates move between releases, so a run that must
    reproduce an earlier one fails loudly here rather than resolving different coordinates. Left
    unset, whatever the server currently serves is used and recorded.
    """
    cfg = yaml.safe_load(genes_yaml.read_text())
    symbols = [g["symbol"] for g in cfg["genes"]]
    flank = int(cfg.get("flank_bp", 0))
    if flank < 0:
        raise ValueError(f"flank_bp is {flank}; a negative flank would shrink the region inside "
                         "the positions it must cover")

    data = _post("/lookup/symbol/homo_sapiens", {"symbols": symbols})
    info = requests.get(f"{ENSEMBL}/info/data", headers=HEADERS, timeout=30)
    info.raise_for_status()
    served = info.json()
    releases = served.get("releases") or []
    if not releases:
        raise ValueError("Ensembl did not report which release it serves, so the coordinates "
                         "below could not be attributed to one")
    if release is not None and str(release) not in {str(r) for r in releases}:
        raise ValueError(f"Ensembl release {release} was requested but the server serves "
                         f"{', '.join(str(r) for r in releases) or 'none'}; coordinates differ "
                         "between releases, so this run would not reproduce the pinned one")

    regions = {}
    for sym in symbols:
        g = data.get(sym)
        if not g:
            raise ValueError(f"Ensembl returned no record for {sym}")
        if g.get("assembly_name") != cfg["genome_build"]:
            raise ValueError(f"{sym}: assembly {g.get('assembly_name')} != {cfg['genome_build']}")
        chrom = f"chr{g['seq_region_name']}"
        spans = _defining_spans(alleles, sym, chrom, cfg["genome_build"])
        starts = [s for s, _ in spans]
        ends = [e for _, e in spans]
        low, high = min(g["start"], *starts), max(g["end"], *ends)
        regions[sym] = {
            "ensembl_id": g["id"],
            "chrom": chrom,
            "start": g["start"],               # 1-based, inclusive
            "end": g["end"],
            "strand": g["strand"],
            "defining_start": min(starts),     # outside start/end for promoter and 3' variants
            "defining_end": max(ends),         # the end of the last REF span, not of its first base
            "padded_start": max(1, low - flank),
            "padded_end": high + flank,
        }
    out = {"source": "Ensembl REST /lookup/symbol",
           # what the server served at resolve time, not a historical release it was asked for
           "ensembl_release_served": releases, "requested_release": release,
           "ensembl_release": releases,        # kept: older reports read this key
           "assembly": cfg["genome_build"], "flank_bp": flank,
           # each region is the union of the Ensembl bounds and the gene's defining positions,
           # so the flank is a margin rather than what makes the targets correct
           "covers_defining_positions": True, "genes": regions}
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


REMOTE_ATTEMPTS = 3


def _fetch_region(url: str, region: dict, sample: str | None) -> list:
    """Every record of one region, read whole or not at all.

    The public hosts drop a read now and then, mid-stream, which surfaces as `OSError: truncated
    file`. Records are collected before any are written so a retry cannot append a partial region
    to what a previous attempt already wrote, and so a transient read does not end the extraction:
    a half-written subset would otherwise be analysed as though the variants it lost were absent.
    """
    last: Exception | None = None
    for attempt in range(1, REMOTE_ATTEMPTS + 1):
        src = None
        try:
            src = _remote(url)
            if sample:
                src.subset_samples([sample])
            return list(src.fetch(region["chrom"], region["padded_start"] - 1, region["padded_end"]))
        except (OSError, ValueError) as exc:                  # htslib read errors arrive as OSError
            last = exc
            if attempt < REMOTE_ATTEMPTS:
                time.sleep(5 * attempt)
        finally:
            if src is not None:
                with contextlib.suppress(Exception):
                    src.close()
    raise RuntimeError(
        f"could not read {region['chrom']}:{region['padded_start']}-{region['padded_end']} from "
        f"{url} after {REMOTE_ATTEMPTS} attempts: {last}"
    ) from last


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
            for rec in _fetch_region(vcf_url.format(chrom=r["chrom"]), r, sample):
                dst.write(rec)
    template.close()
    pysam.tabix_compress(str(tmp), str(out_vcf), force=True)
    # Drop any index left by an earlier fetch first. htslib prefers an existing .csi over the .tbi
    # written below, and a stale one for a file whose regions have since widened fails with
    # "truncated file" - which is what re-fetching after adding a gene used to do.
    for stale in (out_vcf.with_suffix(out_vcf.suffix + ".csi"),
                  out_vcf.with_suffix(out_vcf.suffix + ".tbi")):
        stale.unlink(missing_ok=True)
    pysam.tabix_index(str(out_vcf), preset="vcf", force=True)
    tmp.unlink()
    return out_vcf
