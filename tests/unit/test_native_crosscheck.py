"""Stage 7b: comparison logic for the independent PharmCAT run (no Java / bcftools needed)."""
from pathlib import Path
from types import SimpleNamespace as NS

from pgx.interpretation.pharmcat import PharmcatCall, PharmcatResult
from pgx.interpretation.pharmcat_native import MAX_LISTED, _missing_by_gene, compare, crosscheck, missing_requirements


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
    v = {c.gene: c.verdict for c in compare(f, n, {}).genes}
    assert v == {"A": "MATCH", "B": "OURS_MORE_SPECIFIC", "C": "NATIVE_MORE_SPECIFIC", "D": "DIFFERENT",
                 "E": "OURS_NO_CALL", "F": "NATIVE_NO_CALL", "G": "BOTH_NO_CALL"}


def test_explanations_name_the_missing_position_policy():
    f = findings([gene("TPMT", ["*1/*1"], INFERRED_REF=45)])
    c = compare(f, native({"TPMT": []}), {"TPMT": 47}).genes[0]
    assert c.verdict == "NATIVE_NO_CALL"
    assert "47 defining position(s)" in c.explanation and "inferred reference at 45" in c.explanation

    f = findings([gene("SLCO1B1", ["*1/*15", "*1/*45"], MISSING=1)])
    c = compare(f, native({"SLCO1B1": ["*1/*15"]}), {"SLCO1B1": 33}, absent_to_ref=True).genes[0]
    assert c.verdict == "NATIVE_MORE_SPECIFIC"
    assert "outside the callable BED" in c.explanation and "PharmCAT assumed reference" in c.explanation

    f = findings([gene("CYP2C9", [], MISSING=60)], bed=False)
    c = compare(f, native({"CYP2C9": ["*1/*2"]}), {"CYP2C9": 65}, absent_to_ref=True).genes[0]
    assert c.verdict == "OURS_NO_CALL"
    assert "no callable BED" in c.explanation and "max_missing_fraction" in c.explanation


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
    assert "not found" in missing_requirements(tmp_path / "nope.fa")
    cc = crosscheck(Path("in.vcf.gz"), tmp_path / "native", None, ["TPMT"], "S", findings([]))
    assert cc.error and not cc.genes
