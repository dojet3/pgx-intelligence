#!/usr/bin/env python3
"""Reproducible release validation: runs every sample of config/validation.yaml in every mode
and writes machine-readable results plus a summary, without copying any genomic file.

    python3 scripts/run_validation.py --reference data/references/grch38_pgx_masked.fa.bgz
    python3 scripts/run_validation.py --reference /data/GRCh38.fa --include-wgs

Outputs (docs/validation/ by default):
  results-<release>.json   environment, tool versions, reference, configs (with SHA-256),
                           inputs (source, SHA-256), and per sample x mode: calls, uncertainty,
                           stage-6 PharmCAT agreement, native cross-check, path-free manifest
                           (stage, status, seconds, cumulative max RSS) and whole-process
                           wall time / peak RSS of the largest process in the run.
  summary-<release>.md     tables generated from the JSON.

All numbers describe the machine the script ran on; they are not portable benchmarks.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import time
import tomllib
from datetime import UTC, datetime
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pgx.interpretation.pharmcat import find_jar  # noqa: E402
from pgx.interpretation.pharmcat_native import tool_versions  # noqa: E402
from pgx.runs import read_pointer  # noqa: E402


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def rel(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return path.name


def cmd_out(cmd: list[str]) -> str:
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
        return (p.stdout + p.stderr).strip().splitlines()[0]
    except (OSError, subprocess.SubprocessError, IndexError):
        return "absent"


def java_version() -> str:
    try:
        p = subprocess.run(["java", "-version"], capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.SubprocessError):
        return "absent"
    return next((line.strip() for line in (p.stderr + p.stdout).splitlines() if " version " in line), "unknown")


def environment() -> dict:
    mem = None
    if Path("/proc/meminfo").exists():
        mem = round(int(Path("/proc/meminfo").read_text().split()[1]) / 1024 / 1024, 1)
    git = cmd_out(["git", "-C", str(ROOT), "rev-parse", "HEAD"])
    dirty = subprocess.run(["git", "-C", str(ROOT), "status", "--porcelain", "--untracked-files=no"],
                           capture_output=True, text=True).stdout.strip() != ""
    jar = find_jar()
    return {
        "date_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "git_commit": git, "git_dirty": dirty,
        "pgx_version": tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]["version"],
        "python": platform.python_version(), "platform": platform.platform(),
        "cpus": os.cpu_count(), "memory_gb": mem,
        "java": java_version(),
        "pharmcat_jar_sha256": sha256(jar) if jar else None,
        "pharmcat_knowledge": json.loads((ROOT / "data/references/pharmcat/VERSION.json").read_text()).get("tag"),
        **{f"native_{k}": v for k, v in tool_versions().items()},
    }


def reference_info(ref: Path) -> dict:
    fai = Path(f"{ref}.fai")
    lengths = {line.split("\t")[0]: int(line.split("\t")[1]) for line in fai.read_text().splitlines()}
    masked = "masked" in ref.name
    return {"file": ref.name, "sha256": sha256(ref), "fai_sha256": sha256(fai),
            "type": "region-masked GRCh38 (scripts/build_masked_reference.py, experimental)" if masked
            else "user-supplied GRCh38 FASTA", "contigs": len(lengths),
            "chr1_length": lengths.get("chr1")}


def _fetch(args: list[str]) -> None:
    proc = subprocess.run([sys.executable, "-m", "pgx.cli", "fetch", *args], cwd=ROOT)
    if proc.returncode != 0:
        print(f"warning: `pgx fetch {' '.join(args)}` failed (exit {proc.returncode})", file=sys.stderr)


def ensure_inputs(sample: dict, allow_download: bool) -> Path:
    """Make sure the sample's VCF and (if configured) BED exist; fetch what is missing.

    Raises SystemExit naming every required input that is still missing."""
    vcf = ROOT / sample["vcf"]
    bed = ROOT / sample["bed"] if sample.get("bed") else None
    if "fetch" in sample and (not vcf.exists() or (bed is not None and not bed.exists())):
        _fetch(sample["fetch"])                      # `pgx fetch giab X` provides the VCF subset and the BED
        source, name = sample["fetch"]
        fetched = ROOT / "data/samples" / (f"{name}_giab_pgx.vcf.gz" if source == "giab"
                                           else f"{name}_1kgp_raw_pgx.vcf.gz")
        if not vcf.exists() and fetched.exists():
            vcf = fetched
    if bed is not None and not bed.exists() and "bed_fetch" in sample:
        _fetch(sample["bed_fetch"])
    if not vcf.exists() and allow_download and "url" in sample:
        for suffix in ("", ".tbi"):
            subprocess.run(["curl", "-fL", "--retry", "3", "-o", f"{vcf}{suffix}", sample["url"] + suffix], check=True)
        if sample.get("sha256") and sha256(vcf) != sample["sha256"]:
            raise SystemExit(f"SHA-256 mismatch for {vcf.name}")
    missing = [rel(p) for p in (vcf, bed) if p is not None and not p.exists()]
    if missing:
        hint = (f"`pgx fetch {' '.join(sample['fetch'])}`" if "fetch" in sample
                else "--include-wgs (downloads the VCF)" if "url" in sample else "see config/validation.yaml")
        raise SystemExit(f"{sample['id']}: required input(s) missing: {', '.join(missing)} - provide them via {hint}")
    return vcf


def failures(results: dict) -> list[str]:
    """Every run that did not complete as required: a non-zero exit, a missing result, or a
    native mode whose cross-check was not executed successfully (SKIPPED counts as a failure)."""
    out = []
    for s in results["samples"] + results.get("wgs", []):
        for mode, r in s["modes"].items():
            label = f"{s['id']}/{mode}"
            if r.get("exit_code") != 0 or r.get("error"):
                out.append(f"{label}: {r.get('error') or 'exit ' + str(r.get('exit_code'))}")
            elif "--pharmcat-native" in results["modes"].get(mode, []):
                cc = r.get("native_crosscheck") or {}
                if cc.get("status") != "OK":
                    out.append(f"{label}: native cross-check {cc.get('status', 'missing')} "
                               f"({cc.get('error_kind')}: {cc.get('error')})")
    return out


def md(cell: object) -> str:
    """Escape a value for a Markdown table cell ('|' separates multiple phenotypes)."""
    return str(cell).replace("\\", "\\\\").replace("|", "\\|").replace("\n", " ")


def run_one(vcf: Path, sample: dict, extra: list[str], ref: Path, out: Path) -> dict:
    cmd = [sys.executable, "-m", "pgx.cli", "analyze", "-i", str(vcf), "-o", str(out),
           "--qc-profile", sample.get("qc_profile", "default"), *extra]
    if sample.get("bed"):
        cmd += ["-b", str(ROOT / sample["bed"])]
    if "--pharmcat-native" in extra:
        cmd += ["--reference-fasta", str(ref)]
    t0 = time.time()
    with open(out / "analyze.log", "w") as log:
        proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, cwd=ROOT)
        _, status, usage = os.wait4(proc.pid, 0)
    wall = round(time.time() - t0, 2)
    divisor = 1024 * 1024 if sys.platform == "darwin" else 1024
    record = {"exit_code": os.waitstatus_to_exitcode(status), "wall_seconds": wall,
              "peak_rss_mb_largest_process": round(usage.ru_maxrss / divisor, 1)}
    storages = [p for p in out.iterdir() if (p / "LATEST").exists()]
    if record["exit_code"] != 0 or not storages:
        record["error"] = "analyze failed (see local analyze.log)"
        return record
    run_dir = read_pointer(storages[0])
    findings = json.loads((run_dir / "findings.json").read_text())
    manifest = json.loads((run_dir / "manifest.json").read_text())
    record["stages"] = [{k: s.get(k) for k in ("stage", "status", "seconds", "max_rss_mb")}
                        for s in manifest["stages"]]
    record["genes"] = [{k: g.get(k) for k in (
        "gene", "diplotypes", "phenotype", "activity_score", "status", "diplotype_resolution",
        "phenotype_resolution", "competing_outcomes", "position_sources", "concordant_with_pharmcat",
        "phenotype_concordant_with_pharmcat")} for g in findings["genes"]]
    record["stage6_guidance_comparison"] = findings.get("guidance_comparison")
    record["cpic_drugs_matched"] = sorted({m["drug"] for m in findings["drug_guidance"]["matched"]})
    record["provisional_drugs"] = sorted({m["drug"] for m in findings["drug_guidance"]["matched"]
                                          if m.get("provisional")})
    if findings.get("native_crosscheck"):
        record["native_crosscheck"] = findings["native_crosscheck"]
    return record


def summary(results: dict) -> str:
    lines = [f"# Validation summary {results['release']}", "",
             f"Generated by `scripts/run_validation.py` on {results['environment']['date_utc']} "
             f"(commit `{results['environment']['git_commit'][:10]}`"
             + (", uncommitted changes" if results["environment"]["git_dirty"] else "") + "). "
             f"Machine: {results['environment']['cpus']} CPUs, {results['environment']['memory_gb']} GB RAM, "
             f"Python {results['environment']['python']}. Reference: {results['reference']['type']}.", "",
             "Agreement between tools is a consistency check, not a measure of accuracy.", "",
             "## Our calls and stage-6 PharmCAT agreement (mode `pipeline`)", "",
             "| Sample | Gene | Diplotype(s) | Phenotype | Phenotype resolution "
             "| Same diplotypes as PharmCAT (same input) |",
             "|---|---|---|---|---|---|"]
    for s in results["samples"]:
        r = s["modes"].get("pipeline", {})
        for g in r.get("genes", []):
            lines.append(f"| {s['id']} | {g['gene']} | {md(' or '.join(g['diplotypes']) or 'no call')} | "
                         f"{md(g['phenotype'] or '-')} | {g['phenotype_resolution']} | "
                         f"{g['concordant_with_pharmcat']} |")
    for mode in ("native_default", "native_absent_to_ref"):
        lines += ["", f"## Native PharmCAT cross-check, mode `{mode}`", "",
                  "| Sample | Gene | Diplotype verdict | Preferred-phenotype agreement | Native candidates "
                  "| CPIC drug lists identical |",
                  "|---|---|---|---|---|---|"]
        for s in results["samples"]:
            cc = s["modes"].get(mode, {}).get("native_crosscheck") or {}
            if cc.get("status") != "OK":
                lines.append(f"| {s['id']} | - | {md(cc.get('status', 'not run'))} ({cc.get('error_kind')}) | | | |")
                continue
            for c in cc["genes"]:
                lines.append(f"| {s['id']} | {c['gene']} | {c['diplotype_verdict']} | {c['phenotype_agreement']} | "
                             f"{c['native_count']} | {cc['drug_lists_identical']} |")
    lines += ["", "## Runtime and memory (this machine only)", "",
              "| Sample | Mode | Wall time (s) | Peak RSS, largest process (MB) | Max cumulative Python RSS (MB) |",
              "|---|---|---|---|---|"]
    for s in results["samples"] + results.get("wgs", []):
        for mode, r in s["modes"].items():
            py = max((st.get("max_rss_mb") or 0 for st in r.get("stages", [])), default=None)
            lines.append(f"| {s['id']} | {mode} | {r.get('wall_seconds')} | "
                         f"{r.get('peak_rss_mb_largest_process')} | {py} |")
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser(description="Run the release validation set.")
    ap.add_argument("--reference", type=Path, required=True, help="GRCh38 FASTA for the native modes")
    ap.add_argument("--config", type=Path, default=ROOT / "config/validation.yaml")
    ap.add_argument("--out", type=Path, default=ROOT / "docs/validation")
    ap.add_argument("--samples", nargs="*", help="subset of sample IDs")
    ap.add_argument("--modes", nargs="*", help="subset of modes")
    ap.add_argument("--include-wgs", action="store_true", help="also time the whole-genome input")
    ap.add_argument("--allow-failures", action="store_true",
                    help="exit 0 even if a required run failed or a native cross-check did not run")
    args = ap.parse_args()

    for required in (args.reference, Path(f"{args.reference}.fai")):
        if not required.is_file():
            raise SystemExit(f"--reference: {required.name} not found (a GRCh38 FASTA with .fai is required; "
                             "see scripts/build_masked_reference.py)")
    cfg = yaml.safe_load(args.config.read_text())
    modes = {k: v for k, v in cfg["modes"].items() if not args.modes or k in args.modes}
    results: dict = {
        "release": cfg["release"], "environment": environment(), "reference": reference_info(args.reference),
        "configs": {rel(p): sha256(p) for p in [args.config, ROOT / "config/quality.yaml",
                                                 ROOT / "config/genes.yaml", ROOT / "config/pipeline.yaml"]},
        "qc_profiles": yaml.safe_load((ROOT / "config/quality.yaml").read_text()),
        "modes": modes, "samples": [], "wgs": [],
    }
    args.out.mkdir(parents=True, exist_ok=True)
    groups = [("samples", cfg["samples"])] + ([("wgs", cfg.get("wgs", []))] if args.include_wgs else [])
    with tempfile.TemporaryDirectory(prefix="pgx-validation-") as tmp:
        for group, samples in groups:
            for sample in samples:
                if args.samples and sample["id"] not in args.samples:
                    continue
                vcf = ensure_inputs(sample, allow_download=group == "wgs")
                entry = {"id": sample["id"], "source": sample.get("source"), "url": sample.get("url"),
                         "input": {"file": rel(vcf), "sha256": sha256(vcf), "bytes": vcf.stat().st_size},
                         "bed": ({"file": sample["bed"], "sha256": sha256(ROOT / sample["bed"])}
                                 if sample.get("bed") else None),
                         "qc_profile": sample.get("qc_profile", "default"), "modes": {}}
                for mode, extra in modes.items():
                    out = Path(tmp) / f"{sample['id']}-{mode}"
                    out.mkdir()
                    print(f"{sample['id']:10} {mode:22}", end=" ", flush=True)
                    entry["modes"][mode] = run_one(vcf, sample, list(extra), args.reference, out)
                    r = entry["modes"][mode]
                    print(f"exit={r['exit_code']} {r['wall_seconds']} s, {r['peak_rss_mb_largest_process']} MB")
                    if r.get("error") and (out / "analyze.log").exists():
                        shutil.copy(out / "analyze.log", args.out / f"failed-{sample['id']}-{mode}.log")
                results[group].append(entry)
    (args.out / f"results-{cfg['release']}.json").write_text(json.dumps(results, indent=1) + "\n")
    (args.out / f"summary-{cfg['release']}.md").write_text(summary(results))
    print(f"-> {rel(args.out)}/results-{cfg['release']}.json, summary-{cfg['release']}.md")
    failed = failures(results)
    results_ran = sum(len(s["modes"]) for s in results["samples"] + results["wgs"])
    if results_ran == 0:
        failed.append("no runs were executed (check --samples / --modes)")
    if failed:
        print("\nVALIDATION FAILED:\n  " + "\n  ".join(failed), file=sys.stderr)
        if not args.allow_failures:
            raise SystemExit(1)


if __name__ == "__main__":
    main()
