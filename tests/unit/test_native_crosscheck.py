"""Stage 7b: comparison logic and failure isolation (no Java / bcftools needed)."""
import json
import subprocess
from pathlib import Path
from types import SimpleNamespace as NS

import pytest

import pgx.interpretation.pharmcat_native as nat
from pgx.interpretation.pharmcat import PharmcatCall, PharmcatResult
from pgx.interpretation.pharmcat_native import (
    MAX_LISTED,
    NativeError,
    _missing_by_gene,
    check_reference,
    compare,
    crosscheck,
    load_native_report,
    missing_requirements,
    scrub,
)


def gene(name, dips, phenotype=None, **sources):
    return NS(gene=name, diplotypes=dips, phenotype=phenotype, position_sources=sources)


def findings(genes, bed=True, drugs=()):
    return NS(genes=genes, provenance={"callable_bed": "x.bed" if bed else "none"},
              drug_guidance=NS(matched=[NS(drug=d) for d in drugs]))


def native(calls, drugs=()):
    res = PharmcatResult(available=True, version="3.4.0", cpic_drugs=list(drugs))
    for g, dips in calls.items():
        res.calls[g] = PharmcatCall(gene=g, diplotypes=dips, uncallable=not dips,
                                    per_diplotype={d: {"phenotype": "Normal Metabolizer"} for d in dips})
    return res


def test_verdicts_cover_every_case():
    f = findings([gene("A", ["*1/*2"]), gene("B", ["*1/*2"]), gene("C", ["*1/*2", "*1/*3"]),
                  gene("D", ["*1/*2"]), gene("E", []), gene("F", ["*1/*1"]), gene("G", [])])
    n = native({"A": ["*1/*2"], "B": ["*1/*2", "*1/*4"], "C": ["*1/*2"], "D": ["*1/*3"],
                "E": ["*1/*1"], "F": [], "G": []})
    v = {c.gene: c.diplotype_verdict for c in compare(f, n, {}).genes}
    assert v == {"A": "MATCH", "B": "OURS_MORE_SPECIFIC", "C": "NATIVE_MORE_SPECIFIC", "D": "DIFFERENT",
                 "E": "OURS_NO_CALL", "F": "NATIVE_NO_CALL", "G": "BOTH_NO_CALL"}


def test_explanations_name_the_missing_position_policy():
    f = findings([gene("TPMT", ["*1/*1"], INFERRED_REF=45)])
    c = compare(f, native({"TPMT": []}), {"TPMT": 47}).genes[0]
    assert c.diplotype_verdict == "NATIVE_NO_CALL"
    assert "47 defining position(s)" in "; ".join(c.possible_factors) and "inferred reference at 45" in "; ".join(c.possible_factors)

    f = findings([gene("SLCO1B1", ["*1/*15", "*1/*45"], MISSING=1)])
    c = compare(f, native({"SLCO1B1": ["*1/*15"]}), {"SLCO1B1": 33}, absent_to_ref=True).genes[0]
    assert c.diplotype_verdict == "NATIVE_MORE_SPECIFIC"
    factors = "; ".join(c.possible_factors)
    assert "outside the callable BED" in factors and "PharmCAT assumed reference" in factors

    f = findings([gene("CYP2C9", [], MISSING=60)], bed=False)
    c = compare(f, native({"CYP2C9": ["*1/*2"]}), {"CYP2C9": 65}, absent_to_ref=True).genes[0]
    assert c.diplotype_verdict == "OURS_NO_CALL"
    assert "no callable BED" in "; ".join(c.possible_factors) and "max_missing_fraction" in "; ".join(c.possible_factors)


def test_long_native_lists_are_truncated_but_counted():
    many = [f"*1/*{i}" for i in range(2, 60)]
    c = compare(findings([gene("CYP2C19", ["*1/*1"])]), native({"CYP2C19": many}), {}).genes[0]
    assert len(c.native) == MAX_LISTED and c.native_count == len(many)


def test_drug_lists_are_compared():
    f = findings([gene("TPMT", ["*1/*1"])], drugs=["Azathioprine", "Thioguanine"])
    cc = compare(f, native({"TPMT": ["*1/*1"]}, drugs=["azathioprine", "phenytoin"]), {})
    assert cc.drugs_ours_only == ["thioguanine"] and cc.drugs_native_only == ["phenytoin"]


def test_missing_report_is_counted_per_gene(tmp_path):
    vcf = tmp_path / "native.missing_pgx_var.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                   "chr10\t1\t.\tA\tG\t.\t.\tPX=CYP2C9\n"
                   "chr10\t2\t.\tA\tG\t.\t.\tPX=CYP2C9\n"
                   "chr16\t3\t.\tC\tT\t.\t.\tPX=VKORC1,OTHER\n")
    assert _missing_by_gene(vcf) == {"CYP2C9": 2, "VKORC1": 1, "OTHER": 1}
    assert _missing_by_gene(tmp_path / "absent.vcf") == {}


def test_missing_requirements_are_reported_not_raised(tmp_path):
    assert "reference-fasta" in missing_requirements(None)
    cc = crosscheck(Path("in.vcf.gz"), tmp_path / "native", None, ["TPMT"], "S", findings([]))
    assert cc.status == "SKIPPED" and cc.error_kind == "requirements" and not cc.genes


# ---- failure isolation (P1.2): every failure is contained, typed and path-free --------------



SECRET = "/home/alice/private-genomes"


@pytest.fixture
def ready(monkeypatch, tmp_path):
    """Pretend every requirement is met; individual tests then break one thing."""
    monkeypatch.setattr(nat, "missing_requirements", lambda ref: None)
    monkeypatch.setattr(nat, "check_reference", lambda ref: None)
    monkeypatch.setattr(nat, "tool_versions", lambda: {})
    return tmp_path


def run_cc(tmp_path, **kw):
    f = findings([gene("TPMT", ["*1/*1"])])
    return crosscheck(Path(f"{SECRET}/in.vcf.gz"), tmp_path / "native", Path(f"{SECRET}/ref.fa"),
                      ["TPMT"], "S", f, **kw)


def fake_preprocessor(tmp_path, monkeypatch, body: str) -> None:
    script = tmp_path / "fake_pre.py"
    script.write_text("import sys, pathlib\nout = pathlib.Path(sys.argv[sys.argv.index('-o') + 1])\n" + body)
    monkeypatch.setattr(nat, "PREPROCESSOR", script)


def test_startup_error_is_contained(ready, monkeypatch):
    def boom(*a, **k):
        raise FileNotFoundError(2, "No such file", f"{SECRET}/python")
    monkeypatch.setattr(nat.subprocess, "run", boom)
    cc = run_cc(ready)
    assert cc.status == "FAILED" and cc.error_kind == "startup" and not cc.genes
    assert SECRET not in cc.error


def test_timeout_is_contained(ready, monkeypatch):
    def slow(*a, **k):
        raise subprocess.TimeoutExpired(cmd="x", timeout=1)
    monkeypatch.setattr(nat.subprocess, "run", slow)
    cc = run_cc(ready, timeout=1)
    assert cc.status == "FAILED" and cc.error_kind == "timeout"


def test_tool_error_is_scrubbed(ready, monkeypatch):
    fake_preprocessor(ready, monkeypatch, f"sys.stderr.write('cannot read {SECRET}/in.vcf.gz')\nsys.exit(3)\n")
    cc = run_cc(ready)
    assert cc.status == "FAILED" and cc.error_kind == "tool_error"
    assert SECRET not in cc.error and "in.vcf.gz" in cc.error


def test_missing_output_is_contained(ready, monkeypatch):
    fake_preprocessor(ready, monkeypatch, "sys.exit(0)\n")       # succeeds but writes nothing
    cc = run_cc(ready)
    assert cc.status == "FAILED" and cc.error_kind == "missing_output"


def test_malformed_pharmcat_json_is_contained(ready, monkeypatch):
    fake_preprocessor(ready, monkeypatch, "(out / 'native.preprocessed.vcf.bgz').write_bytes(b'')\n")

    def fake_jar(vcf, out_dir, genes, basename, timeout):
        (out_dir / f"{basename}.report.json").write_text("{not json")
        return nat.parse_report(out_dir / f"{basename}.report.json", genes)
    monkeypatch.setattr(nat, "run_pharmcat", fake_jar)
    cc = run_cc(ready)
    assert cc.status == "FAILED" and cc.error_kind == "malformed_output"


def test_unexpected_exception_is_contained(ready, monkeypatch):
    def broken(*a, **k):
        raise RuntimeError(f"bug near {SECRET}/x")
    monkeypatch.setattr(nat, "run_native", broken)
    cc = run_cc(ready)
    assert cc.status == "FAILED" and cc.error_kind == "internal" and SECRET not in cc.error


def test_load_native_report_errors(tmp_path):
    with pytest.raises(NativeError) as e:
        load_native_report(tmp_path, ["TPMT"])
    assert e.value.kind == "missing_output"
    (tmp_path / "native.report.json").write_text(json.dumps({"genes": ["not", "a", "dict"]}))
    with pytest.raises(NativeError) as e:
        load_native_report(tmp_path, ["TPMT"])
    assert e.value.kind == "malformed_output"


def test_old_bcftools_is_rejected(monkeypatch, tmp_path):
    monkeypatch.setattr(nat, "PREPROCESSOR", tmp_path / "pre")
    monkeypatch.setattr(nat, "POSITIONS", tmp_path / "pos")
    (tmp_path / "pre").write_text("")
    (tmp_path / "pos").write_text("")
    monkeypatch.setattr(nat, "find_jar", lambda: tmp_path / "pre")
    monkeypatch.setattr(nat.shutil, "which", lambda t: "/usr/bin/" + t)
    monkeypatch.setattr(nat, "_tool_version", lambda t: (1, 13))
    assert "bcftools >= 1.18 required (found 1.13)" in missing_requirements(tmp_path / "ref.fa")


def test_reference_index_validation(monkeypatch, tmp_path):
    monkeypatch.setattr(nat, "_positions_contigs", lambda: frozenset({"chr1", "chr2"}))
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\nACGT\n>chr2\nACGT\n")

    def kind_of(path):
        with pytest.raises(NativeError) as e:
            check_reference(path)
        assert e.value.kind == "reference_index"
        return str(e.value)

    assert ".fai" in kind_of(ref)                                     # no index
    (tmp_path / "ref.fa.fai").write_text("chr1\tfour\t6\t4\t5\n")
    assert "not a valid .fai record" in kind_of(ref)                  # malformed index
    (tmp_path / "ref.fa.fai").write_text("chr1\t4\t6\t4\t5\n")
    assert "lacks contigs" in kind_of(ref) and "chr2" in kind_of(ref)  # incomplete reference
    (tmp_path / "ref.fa.fai").write_text("chr1\t4\t6\t4\t5\nchr2\t4\t17\t4\t5\n")
    check_reference(ref)                                              # valid plain FASTA

    import gzip as gz
    plain_gz = tmp_path / "ref2.fa.gz"
    plain_gz.write_bytes(gz.compress(ref.read_bytes()))
    (tmp_path / "ref2.fa.gz.fai").write_text("chr1\t4\t6\t4\t5\nchr2\t4\t17\t4\t5\n")
    assert "not bgzip" in kind_of(plain_gz)                           # gzip is not indexable

    import pysam
    bgz = tmp_path / "ref3.fa.bgz"
    pysam.tabix_compress(str(ref), str(bgz))
    (tmp_path / "ref3.fa.bgz.fai").write_text("chr1\t4\t6\t4\t5\nchr2\t4\t17\t4\t5\n")
    assert ".gzi" in kind_of(bgz)                                     # bgzip needs .gzi too


def test_scrub_removes_absolute_paths():
    msg = scrub("Error: /home/alice/genomes/patient7.vcf.gz and C:\\Users\\bob\\ref.fa failed at line 3")
    assert "alice" not in msg and "bob" not in msg and "patient7.vcf.gz" in msg and "ref.fa" in msg
    assert scrub("plain message") == "plain message"


def test_phenotype_agreement_compares_sets():
    def agree(ours, theirs):
        n = PharmcatResult(available=True, version="3.4.0")
        n.calls["G"] = PharmcatCall(gene="G", diplotypes=list(theirs), uncallable=False,
                                    per_diplotype={d: {"phenotype": p} for d, p in theirs.items()})
        return compare(findings([gene("G", ["*1/*1"], ours)]), n, {}).genes[0].phenotype_agreement
    assert agree("NM", {"*1/*1": "NM"}) == "AGREE"
    assert agree("Indeterminate | NF", {"*1/*1": "NF", "*1/*2": "Indeterminate"}) == "AGREE"
    assert agree("IM", {"*1/*1": "IM", "*1/*3": "Indeterminate"}) == "OVERLAP"   # native less specific
    assert agree("IM", {"*1/*1": "PM"}) == "DISAGREE"
    assert agree(None, {"*1/*1": "PM"}) == "NOT_COMPARABLE"


def test_report_structure_is_checked_before_no_calls_are_trusted(tmp_path):
    from pgx.interpretation.pharmcat_native import validate_report_structure
    rep = tmp_path / "native.report.json"

    def kind(payload):
        rep.write_text(payload if isinstance(payload, str) else json.dumps(payload))
        with pytest.raises(NativeError) as e:
            validate_report_structure(rep, ["TPMT", "NUDT15"])
        return e.value.kind, str(e.value)

    assert kind("[]")[0] == "malformed_output"
    assert kind({"genes": []})[0] == "malformed_output"
    k, msg = kind({"genes": {"TPMT": {"sourceDiplotypes": []}}})          # requested gene absent
    assert k == "malformed_output" and "NUDT15" in msg
    assert kind({"genes": {"TPMT": {"sourceDiplotypes": {}}, "NUDT15": {}}})[0] == "malformed_output"

    # A gene with NO diplotype field is a malformed report, not a no-call. This assertion used to
    # expect the opposite, on an empty-list default that let a missing structure through.
    k, msg = kind({"genes": {"TPMT": {"sourceDiplotypes": []}, "NUDT15": {}}})
    assert k == "malformed_output" and "NUDT15" in msg

    # An explicitly empty list is the genuine no-call.
    rep.write_text(json.dumps({"genes": {"TPMT": {"sourceDiplotypes": []},
                                         "NUDT15": {"recommendationDiplotypes": []}}}))
    validate_report_structure(rep, ["TPMT", "NUDT15"])


def test_activity_scores_are_compared_separately_from_phenotypes():
    """CYP2C9 keys CPIC guidance on the score, so agreeing on the band is not agreeing on it."""
    ours = gene("CYP2C9", ["*1/*2"], "Intermediate Metabolizer")
    ours.activity_scores = ["1.5"]
    n = PharmcatResult(available=True, version="3.4.0")
    n.calls["CYP2C9"] = PharmcatCall(gene="CYP2C9", diplotypes=["*1/*2"], per_diplotype={
        "*1/*2": {"phenotype": "Intermediate Metabolizer", "activity_score": "1.0"}})
    item = compare(findings([ours]), n, {}).genes[0]
    assert item.phenotype_agreement == "AGREE"            # same band
    assert item.activity_score_agreement == "DISAGREE"    # different score
    assert item.ours_activity_score == "1.5" and item.native_activity_scores == ["1.0"]


def test_a_gene_without_activity_scores_is_not_comparable_on_them():
    n = PharmcatResult(available=True, version="3.4.0")
    n.calls["VKORC1"] = PharmcatCall(gene="VKORC1", diplotypes=["C/T"],
                                     per_diplotype={"C/T": {"phenotype": "C/T"}})
    item = compare(findings([gene("VKORC1", ["C/T"], "C/T")]), n, {}).genes[0]
    assert item.activity_score_agreement == "NOT_COMPARABLE" and item.ours_activity_score is None


def _as_agreement(ours_scores, native_scores):
    ours = gene("CYP2C9", ["*1/*2"], "Intermediate Metabolizer")
    ours.activity_scores = ours_scores
    n = PharmcatResult(available=True, version="3.4.0")
    n.calls["CYP2C9"] = PharmcatCall(gene="CYP2C9", diplotypes=["*1/*2"], per_diplotype={
        f"d{i}": {"phenotype": "Intermediate Metabolizer", "activity_score": a}
        for i, a in enumerate(native_scores)})
    return compare(findings([ours]), n, {}).genes[0]


def test_an_unavailable_native_score_is_not_a_disagreement():
    """PharmCAT writes "n/a" where a candidate has no score, and HG001's own CYP2C9 output carries
    one. Filtering only our side made that a DISAGREE."""
    assert _as_agreement(["1.5"], ["n/a"]).activity_score_agreement == "NOT_COMPARABLE"
    assert _as_agreement(["1.5"], [None]).activity_score_agreement == "NOT_COMPARABLE"
    assert _as_agreement(["1.5"], [""]).activity_score_agreement == "NOT_COMPARABLE"
    assert _as_agreement(["1.5"], ["Normal Metabolizer"]).activity_score_agreement == "NOT_COMPARABLE"


def test_equivalent_score_representations_agree():
    for ours, theirs in ((["1"], ["1.0"]), (["1.0"], [1]), (["2.00"], ["2.0"]), ([1.5], ["1.5"])):
        assert _as_agreement(ours, theirs).activity_score_agreement == "AGREE", (ours, theirs)


def test_a_zero_score_is_a_real_score():
    """DPYD aside, 0 is a legitimate CPIC activity score and must not read as "no score"."""
    item = _as_agreement(["0"], [0])
    assert item.activity_score_agreement == "AGREE" and item.ours_activity_score == "0.0"
    assert _as_agreement(["0"], ["2.0"]).activity_score_agreement == "DISAGREE"


def test_uncertainty_survives_when_known_and_unknown_scores_coexist():
    """A side carrying an unknown alongside a known score has not fully agreed with anything."""
    assert _as_agreement(["1.5"], ["1.5", "n/a"]).activity_score_agreement == "OVERLAP"
    assert _as_agreement(["1.5", "n/a"], ["1.5"]).activity_score_agreement == "OVERLAP"
    assert _as_agreement(["1.5"], ["1.0", "1.5"]).activity_score_agreement == "OVERLAP"


def test_disjoint_known_scores_disagree():
    assert _as_agreement(["1.5"], ["1.0"]).activity_score_agreement == "DISAGREE"


def test_activity_score_agreement_is_independent_of_the_phenotype_band():
    item = _as_agreement(["1.5"], ["1.0"])
    assert item.phenotype_agreement == "AGREE" and item.activity_score_agreement == "DISAGREE"


def test_a_phenotype_key_is_not_mistaken_for_an_activity_score():
    """Only numeric lookup keys are scores; "Normal Metabolizer" is not one."""
    ours = gene("TPMT", ["*1/*1"], "Normal Metabolizer")
    ours.activity_scores = ["Normal Metabolizer"]
    n = PharmcatResult(available=True, version="3.4.0")
    n.calls["TPMT"] = PharmcatCall(gene="TPMT", diplotypes=["*1/*1"],
                                   per_diplotype={"*1/*1": {"phenotype": "Normal Metabolizer"}})
    item = compare(findings([ours]), n, {}).genes[0]
    assert item.activity_score_agreement == "NOT_COMPARABLE" and item.ours_activity_score is None


def test_the_matchers_own_output_is_recorded_when_it_differs():
    n = PharmcatResult(available=True, version="3.4.0")
    n.calls["G"] = PharmcatCall(gene="G", diplotypes=["A/B"], source_diplotypes=["A", "B"],
                                per_diplotype={"A/B": {"phenotype": "x"}})
    item = compare(findings([gene("G", ["A/B"], "x")]), n, {}).genes[0]
    assert item.diplotype_verdict == "MATCH"
    assert item.native_source_diplotypes == ["A", "B"]    # kept: it answers a different question
