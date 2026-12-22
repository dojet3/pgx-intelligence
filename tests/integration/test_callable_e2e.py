"""Stage 0b end to end: an alignment turns three no-calls into calls.

Skipped unless `PGX_TEST_CRAM` points at an alignment of NA12878 (a local BAM/CRAM or a URL).
`PGX_TEST_REFERENCE` is required for a CRAM, and `PGX_TEST_INDEX` for a remote one, whose index
htslib will not fetch for itself when the server answers `.crai` with a redirect. Run by the `callable` job of
.github/workflows/release-validation.yml against the public 1000 Genomes 30x CRAM.

The expected calls are NA12878's, and they are the GIAB HG001 truth-set result for the same
person — so this checks the whole chain, not just that the command produced a file.
"""
import json
import os
from pathlib import Path

import pytest

import pgx.pipeline as pipeline
from pgx.coverage import DepthThresholds, depth_profile, summarise, write_bed
from pgx.runs import read_pointer

ROOT = Path(__file__).resolve().parents[2]
CRAM = os.getenv("PGX_TEST_CRAM")
REFERENCE = os.getenv("PGX_TEST_REFERENCE")
INDEX = os.getenv("PGX_TEST_INDEX")
VCF = ROOT / "data/samples/NA12878_1kgp_raw_pgx.vcf.gz"
TARGETS = ROOT / "data/references/pgx_targets.bed"

pytestmark = [
    pytest.mark.getrm,
    pytest.mark.skipif(not CRAM, reason="set PGX_TEST_CRAM to an NA12878 BAM/CRAM"),
    pytest.mark.skipif(not VCF.exists(), reason="run `pgx fetch 1kgp NA12878` first"),
]

# NA12878 = GIAB HG001. Same calls as the truth-set run, from the raw 1000G call set.
EXPECTED = {"CYP2C19": ["*1/*2"], "CYP2C9": ["*1/*2"], "SLCO1B1": ["*1/*15"],
            "TPMT": ["*1/*1"], "NUDT15": ["*1/*1"]}


@pytest.fixture(scope="module")
def callable_bed(tmp_path_factory):
    regions = [(c, int(s), int(e)) for c, s, e, *_ in
               (line.split("\t") for line in TARGETS.read_text().splitlines() if line.strip())]
    bed = tmp_path_factory.mktemp("callable") / "callable.bed"
    report, intervals = summarise(
        depth_profile(CRAM, regions, DepthThresholds(), Path(REFERENCE) if REFERENCE else None,
                      Path(INDEX) if INDEX else None),
        DepthThresholds(), regions_bp=sum(e - s for _, s, e in regions), source=Path(CRAM).name)
    write_bed(intervals, bed)
    return bed, report


def test_the_pgx_regions_are_well_covered(callable_bed):
    _, report = callable_bed
    assert report.mean_depth > 20, "a 30x alignment should average well over 20x here"
    assert report.callable_bp / report.regions_bp > 0.95


def test_the_callable_bed_turns_three_no_calls_into_calls(callable_bed, tmp_path):
    bed, _ = callable_bed
    manifest, findings = pipeline.run(pipeline.RunOptions(
        input_vcf=VCF, output_dir=tmp_path, callable_bed=bed, annotate=False))
    assert findings is not None
    calls = {g.gene: g.diplotypes for g in findings.genes}
    assert {g: calls.get(g) for g in EXPECTED} == EXPECTED, calls
    assert all(g.diplotypes for g in findings.genes), "every gene should be callable now"
    assert findings.conflicts == [], findings.conflicts
    assert read_pointer(tmp_path / manifest.sample) is not None


def test_without_the_bed_three_genes_are_no_called(tmp_path):
    """The control: the same VCF, the same pipeline, no reference-confidence."""
    _, findings = pipeline.run(pipeline.RunOptions(input_vcf=VCF, output_dir=tmp_path, annotate=False))
    assert findings is not None
    uncalled = {g.gene for g in findings.genes if not g.diplotypes}
    assert uncalled == {"CYP2C9", "TPMT", "NUDT15"}


def test_the_sidecar_is_portable(callable_bed):
    _, report = callable_bed
    assert "/" not in report.source and "\\" not in report.source
    assert str(ROOT) not in json.dumps(report.model_dump())
