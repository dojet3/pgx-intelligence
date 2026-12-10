"""Stage 4 helpers, stage 5 parsing, stage 6c lookup rules and the stage 8 validator."""
import json
from pathlib import Path

from pgx.ai_explainer import apply_llm_output, template_explanation, validate
from pgx.annotation import Variant, parse_vep
from pgx.evidence import Findings, GeneFinding
from pgx.interpretation.recommendations import _value_matches
from pgx.targets import CallableRegions, trim

FIX = Path(__file__).resolve().parents[1] / "fixtures"


# ---- stage 4 ---------------------------------------------------------------
def test_trim_matches_split_representations():
    # multiallelic REF=CAAATAAATAAAT ALT=CAAATAAAT is the same deletion as CAAAT>C
    assert trim(100, "CAAATAAATAAAT", "CAAATAAAT") == trim(100, "CAAAT", "C")
    assert trim(5, "AGGAGTC", "AGGAGTCGGAGTC") == (5, "A", "AGGAGTC")


def test_callable_regions(tmp_path):
    bed = tmp_path / "r.bed"
    bed.write_text("chr1\t99\t200\nchr1\t500\t600\n")
    r = CallableRegions(bed, {"chr1"})
    assert r.contains("chr1", 100) and r.contains("chr1", 200)     # BED 0-based half-open
    assert not r.contains("chr1", 99) and not r.contains("chr1", 201)
    assert not r.contains("chr2", 150)


# ---- stage 5 ---------------------------------------------------------------
def test_parse_vep_cyp2c19_star2():
    raw = json.loads((FIX / "vep_rs4244285.json").read_text())
    a = parse_vep(Variant(chrom="chr10", pos=94781859, ref="G", alt="A", gt="0/1"), raw)
    assert a.rsid == "rs4244285" and a.gene == "CYP2C19"
    assert a.consequence == "synonymous_variant"      # VEP != PGx function (it is *2, no function)
    assert a.mane_select and 0.1 < a.gnomad_genomes_af < 0.25


# ---- stage 6c --------------------------------------------------------------
def test_lookup_value_semantics():
    keys = {"CYP2C9": "1.5", "VKORC1": "x", "CYP4F2": None}
    assert _value_matches("1.5", "CYP2C9", keys)
    assert not _value_matches("2.0", "CYP2C9", keys)
    assert _value_matches("Any Result", "VKORC1", keys)
    assert _value_matches("No Result", "CYP4F2", keys)       # gene not tested
    assert _value_matches("No Result", "CYP2D6", keys)       # gene absent from panel


# ---- stage 8 ---------------------------------------------------------------
GENE = GeneFinding(gene="CYP2C19", status="CALLED", diplotypes=["*1/*2"],
                   phenotype="Intermediate Metabolizer",
                   allele_functions={"*1": "Normal function", "*2": "No function"})


def test_validator_accepts_faithful_text():
    assert validate(GENE, "The *1/*2 diplotype makes this person an intermediate metabolizer.") == []


def test_validator_rejects_hallucinations():
    errs = validate(GENE, "This *1/*17 carrier is a rapid metabolizer; give 150 mg clopidogrel.")
    assert any("*17" in e for e in errs)
    assert any("rapid metabolizer" in e for e in errs)
    assert any("dose" in e for e in errs)


def test_rejected_llm_output_falls_back_to_template():
    f = Findings(sample="S", generated_at="now", pipeline_version="0", genes=[GENE])
    fallback = {"CYP2C19": template_explanation(GENE)}
    out = apply_llm_output(f, {"CYP2C19": {"summary": "Poor metabolizer (*2/*2).", "uncertainty": ""},
                               "FAKE1": {"summary": "x"}}, "test-model", fallback)
    assert out["CYP2C19"]["source"] == "template" and "rejected" in out["CYP2C19"]["note"]
    assert "FAKE1" not in out
