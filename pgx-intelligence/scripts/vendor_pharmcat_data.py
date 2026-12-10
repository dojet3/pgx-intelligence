#!/usr/bin/env python3
"""Copy the PharmCAT knowledge files the pipeline needs into data/references/pharmcat/.

Usage:
    git clone --depth 1 --branch v3.4.0 https://github.com/PharmGKB/PharmCAT /tmp/pharmcat
    python scripts/vendor_pharmcat_data.py /tmp/pharmcat

Vendoring a pinned snapshot (instead of downloading at runtime) makes every run
reproducible and records exactly which knowledge version produced a result.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
RES = "src/main/resources/org/pharmgkb/pharmcat"


def main(pharmcat_dir: str) -> None:
    src = Path(pharmcat_dir)
    dst = ROOT / "data/references/pharmcat"
    (dst / "alleles").mkdir(parents=True, exist_ok=True)
    (dst / "phenotypes").mkdir(parents=True, exist_ok=True)

    genes = [g["symbol"] for g in yaml.safe_load((ROOT / "config/genes.yaml").read_text())["genes"]]
    for gene in genes:
        t = src / RES / "definition/alleles" / f"{gene}_translation.json"
        (dst / "alleles" / t.name).write_text(t.read_text())
        p = src / RES / "phenotype" / f"{gene}.json"
        if p.exists():                       # VKORC1 has no phenotype table (single-SNP gene)
            (dst / "phenotypes" / p.name).write_text(p.read_text())

    # CPIC guideline recommendations that involve at least one target gene
    guidance = json.loads((src / RES / "reporter/prescribing_guidance.json").read_text())
    keep = [g for g in guidance["guidelines"]
            if g["guideline"].get("source") == "CPIC"
            and {x.get("symbol") for x in g["guideline"].get("relatedGenes", [])} & set(genes)]
    (dst / "cpic_guidance.json").write_text(json.dumps({"guidelines": keep}, indent=1))

    commit = subprocess.run(["git", "-C", str(src), "rev-parse", "HEAD"],
                            capture_output=True, text=True).stdout.strip()
    tag = subprocess.run(["git", "-C", str(src), "describe", "--tags", "--always"],
                         capture_output=True, text=True).stdout.strip()
    data_version = json.loads((dst / "alleles" / f"{genes[0]}_translation.json").read_text())["version"]
    (dst / "VERSION.json").write_text(json.dumps({
        "source": "https://github.com/PharmGKB/PharmCAT", "tag": tag, "commit": commit,
        "data_version": data_version, "genes": genes,
        "cpic_guidelines": [g["guideline"]["name"] for g in keep]}, indent=2))
    print(f"Vendored {len(genes)} genes and {len(keep)} CPIC guidelines from {tag} ({commit[:8]})")


if __name__ == "__main__":
    main(sys.argv[1])
