"""Stage 0b end to end: an alignment turns three no-calls into calls.

Skipped unless `PGX_TEST_CRAM` points at an alignment of NA12878 (a local BAM/CRAM or a URL).
`PGX_TEST_REFERENCE` is required for a CRAM, and `PGX_TEST_INDEX` for a remote one, whose index
htslib will not fetch for itself when the server answers `.crai` with a redirect. Run by the
`callable` job of .github/workflows/release-validation.yml against the public 1000 Genomes 30x
CRAM.

The expected calls are not this implementation's own output: they are read from
`docs/validation/results-v0.1.0.json`, the recorded v0.1.0 run over the GIAB HG001 truth set.
NA12878 and HG001 are the same person, sequenced and called twice by different projects, so
reproducing those calls from the raw 1000 Genomes call set is evidence about the whole chain. It
is not independent validation: one individual, and GIAB's truth set is a consensus, not ground
truth.

The BED is built by invoking the CLI, so the test and production paths cannot diverge.
"""
import json
import os
from pathlib import Path

import pytest
from typer.testing import CliRunner

import pgx.pipeline as pipeline
from pgx.cli import app
from pgx.runs import read_pointer

ROOT = Path(__file__).resolve().parents[2]
CRAM = os.getenv("PGX_TEST_CRAM")
REFERENCE = os.getenv("PGX_TEST_REFERENCE")
INDEX = os.getenv("PGX_TEST_INDEX")
VCF = ROOT / "data/samples/NA12878_1kgp_raw_pgx.vcf.gz"
RECORDED = ROOT / "docs/validation/results-v0.1.0.json"

pytestmark = [
    pytest.mark.getrm,
    pytest.mark.skipif(not CRAM, reason="set PGX_TEST_CRAM to an NA12878 BAM/CRAM"),
    pytest.mark.skipif(not VCF.exists(), reason="run `pgx fetch 1kgp NA12878` first"),
]


@pytest.fixture(scope="module")
def truth() -> dict[str, dict]:
    """The recorded v0.1.0 HG001 run: same person, GIAB truth set, GIAB confident BED."""
    samples = json.loads(RECORDED.read_text())["samples"]
    hg001 = next(s for s in samples if s["id"] == "HG001")["modes"]["pipeline"]
    return {g["gene"]: g for g in hg001["genes"]}


@pytest.fixture(scope="module")
def callable_bed(tmp_path_factory):
    out = tmp_path_factory.mktemp("callable") / "callable.bed"
    args = ["callable", "-i", CRAM, "-o", str(out)]
    if REFERENCE:
        args += ["--reference", REFERENCE]
    if INDEX:
        args += ["--index", INDEX]
    result = CliRunner().invoke(app, args, catch_exceptions=False)
    assert result.exit_code == 0, result.output
    return out, json.loads(out.with_suffix(".json").read_text())


@pytest.fixture(scope="module")
def findings(callable_bed, tmp_path_factory):
    bed, _ = callable_bed
    out = tmp_path_factory.mktemp("run")
    manifest, findings = pipeline.run(pipeline.RunOptions(
        input_vcf=VCF, output_dir=out, callable_bed=bed, annotate=False))
    assert findings is not None and read_pointer(out / manifest.sample) is not None
    return findings


def test_the_pgx_regions_are_well_covered(callable_bed):
    _, report = callable_bed
    assert report["mean_depth"] > 20, "a 30x alignment should average well over 20x here"
    assert report["callable_bp"] / report["regions_bp"] > 0.95
    assert report["thresholds"]["min_depth"] >= 1


def test_pharmcat_actually_ran(findings):
    """An empty conflicts list means nothing if the comparison never happened."""
    assert findings.provenance.get("pharmcat_jar", "").startswith("3.")
    assert all(g.concordant_with_pharmcat is not None for g in findings.genes)
    assert all(g.pharmcat_diplotypes for g in findings.genes)
    assert findings.guidance_comparison is not None


def test_every_gene_is_callable_and_agrees_with_the_recorded_truth_run(findings, truth):
    """The recorded run is a v0.1.0 artifact, so it covers that release's six genes. Genes added
    since are checked against PharmCAT in the same run instead - re-recording the truth file to
    include them would make it agree with the code by construction."""
    for gene in findings.genes:
        assert gene.diplotypes, f"{gene.gene} should be callable once a BED supplies the evidence"
        if gene.gene not in truth:
            assert gene.concordant_with_pharmcat, (gene.gene, gene.pharmcat_diplotypes)
            continue
        recorded = set(truth[gene.gene]["diplotypes"])
        assert set(gene.diplotypes) <= recorded, (gene.gene, gene.diplotypes, sorted(recorded))
    assert set(truth) <= {g.gene for g in findings.genes}      # none of the recorded genes dropped
    calls = {g.gene: g.diplotypes for g in findings.genes}
    assert calls["VKORC1"] == truth["VKORC1"]["diplotypes"]      # rs9923231 genotype, not a star allele
    assert set(calls["SLCO1B1"]) < set(truth["SLCO1B1"]["diplotypes"])   # strictly more specific here
    assert findings.conflicts == [], findings.conflicts


def test_every_region_was_actually_read(callable_bed):
    """A server that stops answering mid-run leaves later regions looking uncovered. The run that
    found this read only chr10 and reported 15x instead of 31x; nothing failed at the time."""
    _, report = callable_bed
    assert report["regions_without_a_single_read"] == []
    thin = {g: v for g, v in report["genes"].items() if v["fraction"] <= 0.95}
    assert not thin, (f"{sorted(thin)} came back thinly covered; a complete 30x alignment of the "
                      f"PGx regions is expected here, so suspect the alignment or the transfer: {thin}")


def test_the_evidence_behind_each_call_is_recorded(findings):
    """Every defining position should be accounted for, and the counts should say how.

    With a complete alignment nothing is MISSING; if this fails, check the coverage test above
    first, since an incomplete transfer shows up there."""
    for gene in findings.genes:
        sources = gene.position_sources
        assert sum(sources.values()) == gene.positions_total
        assert sources.get("MISSING", 0) == 0, (gene.gene, sources)
        observed = sources.get("OBSERVED", 0) + sources.get("REF_CALL", 0)
        assert sources.get("INFERRED_REF", 0) > 0 or observed == gene.positions_total, (gene.gene, sources)


def test_without_the_bed_four_genes_are_no_called(tmp_path):
    """The control: the same VCF, the same pipeline, no reference-confidence."""
    _, findings = pipeline.run(pipeline.RunOptions(input_vcf=VCF, output_dir=tmp_path, annotate=False))
    assert findings is not None
    uncalled = {g.gene for g in findings.genes if not g.diplotypes}
    assert uncalled == {"CYP2C9", "TPMT", "NUDT15", "CYP3A5"}   # CYP3A5 joined them in v0.2.0


def test_the_sidecar_is_portable(callable_bed):
    _, report = callable_bed
    assert "/" not in report["source"] and "\\" not in report["source"] and "?" not in report["source"]
    assert str(ROOT) not in json.dumps(report)
