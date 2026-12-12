"""Phase 2 scientific behaviour on a toy genome, run through the real stages
(normalisation -> QC -> target extraction -> matcher).

Toy gene TOY on chr1 (400 bp, random but fixed sequence):
    position 100  SNV  REF>T   (defines *2 and *3)
    position 200  SNV  REF>T   (defines *3 only)
*1 = reference, *2 = 100T, *3 = 100T + 200T. No allele has 200T alone.
"""
import json
import random
from pathlib import Path

import pysam
import pytest

from pgx.annotation import Annotation
from pgx.evidence import integrate
from pgx.interpretation.matcher import GeneDefinition, match_gene
from pgx.interpretation.recommendations import DrugGuidance
from pgx.normalization import normalize_vcf
from pgx.quality import QCConfig, evaluate, headline, run_qc
from pgx.targets import extract_targets

random.seed(7)
SEQ = "".join(random.choice("ACG") for _ in range(400))     # no T in the reference: T is always ALT
R100, R200 = SEQ[99], SEQ[199]

TRANSLATION = {
    "gene": "TOY", "chromosome": "chr1", "version": "toy", "suballelesMap": {},
    "variants": [{"chromosome": "chr1", "position": 100, "rsid": "rs100", "ref": R100, "alts": ["T"]},
                 {"chromosome": "chr1", "position": 200, "rsid": "rs200", "ref": R200, "alts": ["T"]}],
    "namedAlleles": [
        {"name": "*1", "alleles": [R100, R200], "reference": True, "score": 2},
        {"name": "*2", "alleles": ["T", None], "reference": False, "score": 1},
        {"name": "*3", "alleles": ["T", "T"], "reference": False, "score": 2}]}
PHENO = {"haplotypes": {"*1": "Normal function", "*2": "No function", "*3": "No function"},
         "diplotypes": [{"diplotypekey": {"*1": 2}, "phenotype": "Normal Metabolizer", "lookupkey": "NM"},
                        {"diplotypekey": {"*1": 1, "*3": 1}, "phenotype": "Intermediate Metabolizer",
                         "lookupkey": "IM"},
                        {"diplotypekey": {"*1": 1, "*2": 1}, "phenotype": "Intermediate Metabolizer",
                         "lookupkey": "IM"}]}
FMT = ('##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
       '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
       '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
       '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Min DP in block">\n'
       '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
       '##INFO=<ID=END,Number=1,Type=Integer,Description="End of block">\n'
       '##ALT=<ID=NON_REF,Description="Any other allele">\n'
       '##FILTER=<ID=PASS,Description="ok">\n##FILTER=<ID=LowQual,Description="low">\n')


@pytest.fixture()
def toy(tmp_path):
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{SEQ}\n")
    pysam.faidx(str(fa))
    defs = tmp_path / "alleles"
    defs.mkdir()
    (defs / "TOY_translation.json").write_text(json.dumps(TRANSLATION))
    bed = tmp_path / "callable.bed"
    bed.write_text("chr1\t0\t400\n")
    return tmp_path, fa, defs, bed


def run_chain(toy, rows, bed=True, profile=None, fmt="GT:GQ:DP", translation=None, bed_lines=None):
    """rows: VCF body lines (after CHROM..INFO). Returns (targets for TOY, matcher result)."""
    tmp, fa, defs, bedfile = toy
    translation = translation or TRANSLATION
    (defs / "TOY_translation.json").write_text(json.dumps(translation))
    if bed_lines is not None:
        bedfile.write_text("".join(f"chr1\t{s}\t{e}\n" for s, e in bed_lines))
    hdr = f"##fileformat=VCFv4.2\n##contig=<ID=chr1,length={len(SEQ)}>\n{FMT}"
    hdr += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    body = "\n".join(r if r.count("\t") >= 9 else f"{r}\t{fmt}" for r in rows)
    plain = tmp / "in.vcf"
    plain.write_text(hdr + (body.replace("{F}", fmt) + "\n" if rows else ""))
    gz = tmp / "in.vcf.gz"
    pysam.tabix_compress(str(plain), str(gz), force=True)
    pysam.tabix_index(str(gz), preset="vcf", force=True)
    norm = normalize_vcf(gz, str(fa), tmp / "norm.vcf.gz", "S1")
    assert norm.ref_mismatches == 0
    cfg = QCConfig.from_yaml(Path(__file__).resolve().parents[2] / "config/quality.yaml", profile)
    run_qc(tmp / "norm.vcf.gz", tmp / "qc.vcf.gz", "S1", cfg)
    t = extract_targets(tmp / "qc.vcf.gz", "S1", defs, ["TOY"], bedfile if bed else None, tmp / "t.vcf.gz")
    return t.genes["TOY"], match_gene(GeneDefinition(translation, PHENO), t.genes["TOY"])


def src(gene_targets, pos):
    return next(c for c in gene_targets.calls if c.position == pos)


def snv(pos, ref, gt="0/1", qual="50", filt="PASS", fields="99:30", alt="T"):
    return f"chr1\t{pos}\t.\t{ref}\t{alt}\t{qual}\t{filt}\t.\tGT:GQ:DP\t{gt}:{fields}"


# ---- missing evidence never becomes a reference call -------------------------
def test_upstream_deletion_blocks_inferred_ref(toy):
    # deletion at 195 removes 196-205 on one haplotype -> position 200 is not a reference call
    dele = f"chr1\t195\t.\t{SEQ[194:205]}\t{SEQ[194]}\t50\tPASS\t.\tGT:GQ:DP\t0/1:99:30"
    t, _ = run_chain(toy, [dele])
    assert src(t, 200).source == "AMBIGUOUS" and "deletion" in src(t, 200).note
    assert src(t, 100).source == "INFERRED_REF"                 # unaffected position


def test_unknown_allele_failing_qc_blocks_inferred_ref(toy):
    t, _ = run_chain(toy, [snv(200, R200, alt="A" if R200 != "A" else "C", fields="5:30")])  # GQ 5
    assert src(t, 200).source == "FAILED_QC"
    assert src(t, 100).source == "INFERRED_REF"


def test_missing_metrics_are_unverified_not_pass(toy):
    rows = [f"chr1\t100\t.\t{R100}\tT\t50\tPASS\t.\tGT\t0/1"]          # no GQ/DP
    t, res = run_chain(toy, rows, fmt="GT")
    assert src(t, 100).source == "UNVERIFIED"
    t2, res2 = run_chain(toy, rows, fmt="GT", profile="truth_set")    # curated truth set
    assert src(t2, 100).source == "OBSERVED"


@pytest.mark.parametrize("record, reason", [
    (lambda: snv(100, R100, filt="."), "QUALITY_UNKNOWN"),          # FILTER not applied
    (lambda: snv(100, R100, qual="."), "QUALITY_UNKNOWN"),          # QUAL missing
    (lambda: snv(100, R100, filt="LowQual"), "FILTERED"),           # failure outranks unknown
])
def test_qc_status_precedence(toy, record, reason):
    tmp = toy[0]
    p = tmp / "q.vcf"
    p.write_text(f"##fileformat=VCFv4.2\n##contig=<ID=chr1,length=400>\n{FMT}"
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" + record() + "\n")
    rec = next(iter(pysam.VariantFile(str(p))))
    assert headline(evaluate(rec, "S1", QCConfig())) == reason


# ---- gVCF reference blocks -----------------------------------------------------
def block(start, end, gq=40, min_dp=20):
    return (f"chr1\t{start}\t.\t{SEQ[start - 1]}\t<NON_REF>\t.\t.\tEND={end}\tGT:GQ:MIN_DP\t0/0:{gq}:{min_dp}")


def test_passing_ref_block_is_reference_evidence(toy):
    t, res = run_chain(toy, [block(1, 400)], bed=False, profile="truth_set")
    assert src(t, 100).source == "REF_CALL" and "reference block" in src(t, 100).note
    assert [d.name for d in res.diplotypes] == ["*1/*1"]


def test_failing_ref_block_is_not(toy):
    t, _ = run_chain(toy, [block(1, 400, gq=5)], bed=False, profile="truth_set")
    assert src(t, 100).source == "FAILED_QC"


def test_gvcf_variant_site_is_not_mistaken_for_a_block(toy):
    rows = [block(1, 99), f"chr1\t100\t.\t{R100}\tT,<NON_REF>\t50\tPASS\t.\tGT:GQ:DP\t0/1:99:30",
            block(101, 400)]
    t, res = run_chain(toy, rows, bed=False, profile="truth_set")
    assert src(t, 100).source == "OBSERVED" and sorted(src(t, 100).alleles) == sorted([R100, "T"])
    assert src(t, 200).source == "REF_CALL"
    assert [d.name for d in res.diplotypes] == ["*1/*2"]


# ---- phasing ------------------------------------------------------------------
def phased(pos, ref, gt, ps=1000):
    return f"chr1\t{pos}\t.\t{ref}\tT\t50\tPASS\t.\tGT:GQ:DP:PS\t{gt}:99:30:{ps}"


def test_unphased_double_het_enumerates_orientations(toy):
    t, res = run_chain(toy, [snv(100, R100), snv(200, R200)])
    assert [d.name for d in res.diplotypes] == ["*1/*3"] and res.phase_blocks == 2


def test_phased_cis_is_one_block(toy):
    t, res = run_chain(toy, [phased(100, R100, "1|0"), phased(200, R200, "1|0")])
    assert src(t, 100).phased and src(t, 100).phase_set == 1000 and src(t, 100).alleles == ["T", R100]
    assert res.phase_blocks == 1 and [d.name for d in res.diplotypes] == ["*1/*3"]
    assert not res.alternatives


def test_phased_trans_excludes_impossible_diplotype(toy):
    # 100T and 200T on different chromosomes: *1/*3 is impossible; 200T alone matches no allele
    t, res = run_chain(toy, [phased(100, R100, "1|0"), phased(200, R200, "0|1")])
    assert res.phase_blocks == 1
    assert res.status == "NO_CALL" and not res.diplotypes


def test_different_phase_sets_are_independent(toy):
    t, res = run_chain(toy, [phased(100, R100, "1|0", ps=1), phased(200, R200, "0|1", ps=2)])
    assert res.phase_blocks == 2 and [d.name for d in res.diplotypes] == ["*1/*3"]


# ---- resolution levels and annotation join ---------------------------------------
def test_resolution_levels(toy):
    _, res = run_chain(toy, [snv(100, R100)])
    assert (res.diplotype_resolution, res.phenotype_resolution) == ("UNIQUE", "UNIQUE")


def test_annotation_is_joined_on_full_allele(toy):
    t, res = run_chain(toy, [snv(100, R100)])
    other = "A" if R100 != "A" else "C"
    anns = {f"chr1:100:{R100}:{other}": Annotation(key=f"chr1:100:{R100}:{other}", consequence="WRONG_ALLELE"),
            f"chr1:100:{R100}:T": Annotation(key=f"chr1:100:{R100}:T", consequence="missense_variant")}
    f = integrate("S1", type("T", (), {"genes": {"TOY": t}})(), {"TOY": res}, anns, None,
                  DrugGuidance(), {}, {})
    ev = f.genes[0].evidence_variants[0]
    assert ev.consequence == "missense_variant"


# ======================= PR #3 review follow-ups ===============================
OTHER = {"A": "C", "C": "G", "G": "A"}                       # a non-T base different from REF


def other(base):
    return OTHER[base]


# ---- P1.1 no false reference inference ----------------------------------------
def test_partial_genotype_on_overlapping_record_blocks_reference(toy):
    rows = [f"chr1\t200\t.\t{R200}\t{other(R200)}\t50\tPASS\t.\tGT:GQ:DP\t./1:99:30"]
    t, _ = run_chain(toy, rows)
    assert src(t, 200).source == "FAILED_QC" and "PARTIAL_GENOTYPE" in src(t, 200).note


def test_unconfirmed_non_carriage_blocks_reference(toy):
    # an explicit 0/0 that failed QC is not confirmation of the reference allele
    t, _ = run_chain(toy, [snv(200, R200, gt="0/0", filt="LowQual")])
    assert src(t, 200).source == "FAILED_QC"


def test_carried_symbolic_allele_is_never_reference(toy):
    rows = [f"chr1\t195\t.\t{SEQ[194]}\t<DEL>\t50\tPASS\tEND=210\tGT:GQ:DP\t0/1:99:30"]
    t, _ = run_chain(toy, rows)
    assert src(t, 200).source in ("FAILED_QC", "AMBIGUOUS") and src(t, 200).alleles is None


def test_deletion_anchored_at_the_position_does_not_affect_it(toy):
    # pick a length that bcftools cannot left-shift (last deleted base != anchor base)
    n = next(k for k in range(2, 10) if SEQ[99 + k - 1] != SEQ[99])
    dele = f"chr1\t100\t.\t{SEQ[99:99 + n]}\t{SEQ[99]}\t50\tPASS\t.\tGT:GQ:DP\t0/1:99:30"
    t, _ = run_chain(toy, [dele])
    assert src(t, 100).source in ("REF_CALL", "INFERRED_REF")     # anchor base is unchanged


def test_insertion_after_the_position_does_not_affect_it(toy):
    ins = f"chr1\t100\t.\t{R100}\t{R100}TT\t50\tPASS\t.\tGT:GQ:DP\t0/1:99:30"
    t, _ = run_chain(toy, [ins])
    assert src(t, 100).source in ("REF_CALL", "INFERRED_REF")


def test_allele_of_another_definition_position_that_changes_bases_is_not_skipped(toy):
    # definitions: a deletion at 150 removing 151-153, and an SNV at 152
    tr = json.loads(json.dumps(TRANSLATION))
    tr["variants"] = [{"chromosome": "chr1", "position": 150, "rsid": "rsDel", "ref": SEQ[149:153],
                       "alts": [SEQ[149]]},
                      {"chromosome": "chr1", "position": 152, "rsid": "rsSnv", "ref": SEQ[151], "alts": ["T"]}]
    tr["namedAlleles"] = [{"name": "*1", "alleles": [SEQ[149:153], SEQ[151]], "reference": True, "score": 2},
                          {"name": "*2", "alleles": [SEQ[149], None], "reference": False, "score": 1}]
    dele = f"chr1\t150\t.\t{SEQ[149:153]}\t{SEQ[149]}\t50\tPASS\t.\tGT:GQ:DP\t0/1:99:30"
    t, _ = run_chain(toy, [dele], translation=tr)
    assert src(t, 150).source == "OBSERVED"
    assert src(t, 152).source == "AMBIGUOUS" and "another definition position" in src(t, 152).note


def _two_alt_translation():
    tr = json.loads(json.dumps(TRANSLATION))
    tr["variants"][0]["alts"] = ["T", other(R100)]
    tr["namedAlleles"].append({"name": "*4", "alleles": [other(R100), None], "reference": False, "score": 1})
    return tr


def test_equivalent_duplicate_records_stay_heterozygous(toy):
    # the same het written twice, once as 0/1 and once as 1/0 (unphased): still ONE copy
    t, res = run_chain(toy, [snv(100, R100, gt="0/1"), snv(100, R100, gt="1/0")])
    c = src(t, 100)
    assert c.source == "OBSERVED" and sorted(c.alleles) == sorted([R100, "T"]) and not c.phased
    assert [d.name for d in res.diplotypes] == ["*1/*2"]


def test_contradictory_dosage_is_ambiguous(toy):
    t, _ = run_chain(toy, [snv(100, R100, gt="0/0"), snv(100, R100, gt="1/1")])
    assert src(t, 100).source == "AMBIGUOUS" and "dosage" in src(t, 100).note


def test_unphased_order_is_not_phase(toy):
    # two different ALTs, each 1/0 unphased: a T/X heterozygote, not a conflict
    rows = [snv(100, R100, gt="1/0"), snv(100, R100, gt="1/0", alt=other(R100))]
    t, _ = run_chain(toy, rows, translation=_two_alt_translation())
    c = src(t, 100)
    assert c.source == "OBSERVED" and sorted(c.alleles) == sorted(["T", other(R100)]) and not c.phased


def test_phased_records_on_the_same_haplotype_conflict(toy):
    rows = [phased(100, R100, "1|0"), f"chr1\t100\t.\t{R100}\t{other(R100)}\t50\tPASS\t.\tGT:GQ:DP:PS\t1|0:99:30:1000"]
    t, _ = run_chain(toy, rows, translation=_two_alt_translation())
    assert src(t, 100).source == "AMBIGUOUS" and "haplotype" in src(t, 100).note


def test_phased_records_disagreeing_on_orientation_conflict(toy):
    t, _ = run_chain(toy, [phased(100, R100, "1|0"), phased(100, R100, "0|1")])
    assert src(t, 100).source == "AMBIGUOUS"


def test_split_multiallelic_het_alt_reconstructs_both_alts(toy):
    rows = [f"chr1\t100\t.\t{R100}\tT,{other(R100)}\t50\tPASS\t.\tGT:GQ:DP\t1/2:99:30"]
    t, res = run_chain(toy, rows, translation=_two_alt_translation())
    assert src(t, 100).source == "OBSERVED" and sorted(src(t, 100).alleles) == sorted(["T", other(R100)])
    rows = [f"chr1\t100\t.\t{R100}\tT,{other(R100)}\t50\tPASS\t.\tGT:GQ:DP:PS\t1|2:99:30:7"]
    t, _ = run_chain(toy, rows, translation=_two_alt_translation())
    assert src(t, 100).alleles == ["T", other(R100)] and src(t, 100).phased     # phase kept


def test_homozygous_alt_from_split_record(toy):
    t, res = run_chain(toy, [snv(100, R100, gt="1/1")])
    assert src(t, 100).alleles == ["T", "T"] and [d.name for d in res.diplotypes] == ["*2/*2"]


# ---- candidate-level functional uncertainty (final follow-up, P1.1) ------------------
PHENO_PM = {"haplotypes": {"*1": "Normal function", "*2": "No function", "*3": "No function",
                           "*5": "No function"},
            "diplotypes": [
                {"diplotypekey": {"*1": 2}, "phenotype": "Normal Metabolizer", "lookupkey": "NM"},
                {"diplotypekey": {"*1": 1, "*2": 1}, "phenotype": "Intermediate Metabolizer", "lookupkey": "IM"},
                {"diplotypekey": {"*1": 1, "*5": 1}, "phenotype": "Intermediate Metabolizer", "lookupkey": "IM"},
                {"diplotypekey": {"*2": 1, "*5": 1}, "phenotype": "Poor Metabolizer", "lookupkey": "PM"},
                {"diplotypekey": {"*2": 2}, "phenotype": "Poor Metabolizer", "lookupkey": "PM"},
                {"diplotypekey": {"*5": 2}, "phenotype": "Poor Metabolizer", "lookupkey": "PM"}]}


def test_missing_data_hiding_a_poor_metabolizer_is_not_unique(toy, tmp_path):
    """*1/*2 (IM) is preferred, but position 300 (defines no-function *5) is uncalled, so *5/*2 (PM)
    is equally compatible. 'No function' is already in the called diplotype, so an allele-level
    check would miss it; the diplotype-level check must not."""
    tr = json.loads(json.dumps(TRANSLATION))
    tr["variants"].append({"chromosome": "chr1", "position": 300, "rsid": "rs300", "ref": SEQ[299], "alts": ["T"]})
    for a in tr["namedAlleles"]:
        a["alleles"].append(SEQ[299] if a["name"] == "*1" else None)
    tr["namedAlleles"].append({"name": "*5", "alleles": [None, None, "T"], "reference": False, "score": 1})
    t, _ = run_chain(toy, [snv(100, R100)], translation=tr, bed_lines=[(0, 250)])    # 300 outside BED
    assert src(t, 300).source == "MISSING"
    res = match_gene(GeneDefinition(tr, PHENO_PM), t, max_missing_fraction=0.5)
    assert [d.name for d in res.diplotypes] == ["*1/*2"]                 # preferred is kept
    assert res.diplotypes[0].phenotype == "Intermediate Metabolizer"
    assert res.phenotype_resolution == "PARTIAL"                        # not biological certainty
    assert any("*2/*5" in c and "Poor Metabolizer" in c for c in res.competing_outcomes)
    # guidance: provisional, never definitive
    from pgx.interpretation.recommendations import lookup
    g = {"guidelines": [{"guideline": {"name": "Toy", "source": "CPIC", "relatedGenes": [{"symbol": "TOY"}],
                                       "relatedChemicals": [{"name": "toyamide"}]}, "url": None, "citations": [],
                         "recommendations": [{"lookupKey": [{"TOY": "IM"}], "text": {"html": "x"}}]}]}
    p = tmp_path / "g.json"
    p.write_text(json.dumps(g))
    assert lookup(p, {"TOY": res}).matched[0].provisional


def test_lower_ranked_phasing_with_other_outcome_is_surfaced(toy):
    """Unphased double het: cis = *1/*3 (preferred), trans = *2/*4 with a different phenotype."""
    tr = json.loads(json.dumps(TRANSLATION))
    tr["namedAlleles"].append({"name": "*4", "alleles": [None, "T"], "reference": False, "score": 1})
    pheno = {"haplotypes": {"*1": "Normal function", "*2": "No function", "*3": "No function",
                            "*4": "Decreased function"},
             "diplotypes": PHENO["diplotypes"] + [
                 {"diplotypekey": {"*2": 1, "*4": 1}, "phenotype": "Poor Metabolizer", "lookupkey": "PM"}]}
    t, _ = run_chain(toy, [snv(100, R100), snv(200, R200)], translation=tr)
    res = match_gene(GeneDefinition(tr, pheno), t)
    assert [d.name for d in res.diplotypes] == ["*1/*3"]
    assert res.phenotype_resolution == "PARTIAL"
    assert any(c.startswith("*2/*4") for c in res.competing_outcomes)
    # with known phase (cis), the trans candidate is impossible -> fully resolved
    t2, _ = run_chain(toy, [phased(100, R100, "1|0"), phased(200, R200, "1|0")], translation=tr)
    res2 = match_gene(GeneDefinition(tr, pheno), t2)
    assert res2.phenotype_resolution == "UNIQUE" and not res2.competing_outcomes


def test_non_diploid_genotype_is_rejected(toy):
    t, _ = run_chain(toy, [snv(100, R100, gt="1")])
    assert src(t, 100).source == "FAILED_QC" and src(t, 100).alleles is None


# ---- P1.2 gVCF reference-block QC ------------------------------------------------
def block2(start, end, gq=40, min_dp=20, dp=None, filt="."):
    fmt, vals = "GT:GQ:MIN_DP", f"0/0:{gq}:{min_dp}"
    if dp is not None:
        fmt, vals = fmt + ":DP", vals + f":{dp}"
    return f"chr1\t{start}\t.\t{SEQ[start - 1]}\t<NON_REF>\t.\t{filt}\tEND={end}\t{fmt}\t{vals}"


def test_ref_block_passes_under_the_default_profile(toy):
    t, res = run_chain(toy, [block2(1, 400)], bed=False)          # default profile, FILTER '.'
    assert src(t, 100).source == "REF_CALL" and [d.name for d in res.diplotypes] == ["*1/*1"]


def test_ref_block_prefers_min_dp(toy):
    t, _ = run_chain(toy, [block2(1, 400, min_dp=3, dp=50)], bed=False)
    assert src(t, 100).source == "FAILED_QC"


def test_ref_block_with_a_named_filter_fails(toy):
    t, _ = run_chain(toy, [block2(1, 400, filt="LowQual")], bed=False)
    assert src(t, 100).source == "FAILED_QC"


def _deletion_definition():
    tr = json.loads(json.dumps(TRANSLATION))
    tr["variants"] = [{"chromosome": "chr1", "position": 150, "rsid": "rsDel", "ref": SEQ[149:155],
                       "alts": [SEQ[149]]}]
    tr["namedAlleles"] = [{"name": "*1", "alleles": [SEQ[149:155]], "reference": True, "score": 1},
                          {"name": "*2", "alleles": [SEQ[149]], "reference": False, "score": 1}]
    return tr


def test_ref_block_covering_only_part_of_a_definition_is_not_evidence(toy):
    t, _ = run_chain(toy, [block2(1, 152)], bed=False, translation=_deletion_definition())
    assert src(t, 150).source == "MISSING"


def test_adjacent_passing_blocks_together_cover_a_definition(toy):
    t, _ = run_chain(toy, [block2(1, 152), block2(153, 400)], bed=False, translation=_deletion_definition())
    assert src(t, 150).source == "REF_CALL"


# ---- P1.3 callable-region coverage ----------------------------------------------
def test_indel_crossing_a_confident_region_boundary_is_not_inferred(toy):
    t, _ = run_chain(toy, [], translation=_deletion_definition(), bed_lines=[(0, 151)])
    assert src(t, 150).source == "MISSING"
    t, _ = run_chain(toy, [], translation=_deletion_definition(), bed_lines=[(0, 400)])
    assert src(t, 150).source == "INFERRED_REF"


def test_overlapping_bed_intervals_are_merged(toy):
    t, _ = run_chain(toy, [], translation=_deletion_definition(), bed_lines=[(100, 152), (140, 300)])
    assert src(t, 150).source == "INFERRED_REF"


# ---- P2 ------------------------------------------------------------------------
def test_each_carried_alt_gets_its_own_annotation(toy):
    tr = json.loads(json.dumps(TRANSLATION))
    tr["variants"][0]["alts"] = ["T", other(R100)]
    tr["namedAlleles"].append({"name": "*4", "alleles": [other(R100), None], "reference": False, "score": 1})
    rows = [f"chr1\t100\t.\t{R100}\tT,{other(R100)}\t50\tPASS\t.\tGT:GQ:DP\t1/2:99:30"]
    t, res = run_chain(toy, rows, translation=tr)
    anns = {f"chr1:100:{R100}:{a}": Annotation(key=f"chr1:100:{R100}:{a}", consequence=f"cons_{a}")
            for a in ("T", other(R100))}
    f = integrate("S1", type("T", (), {"genes": {"TOY": t}})(), {"TOY": res}, anns, None, DrugGuidance(), {}, {})
    rows_100 = [ev for ev in f.genes[0].evidence_variants if ev.position == 100]
    assert {ev.consequence for ev in rows_100} == {"cons_T", f"cons_{other(R100)}"}


def test_qc_reports_call_rate_and_pass_rate_separately(toy):
    tmp = toy[0]
    run_chain(toy, [snv(100, R100), snv(200, R200, fields="5:30")])
    from pgx.quality import QCConfig as C
    rep = run_qc(tmp / "norm.vcf.gz", tmp / "qc2.vcf.gz", "S1", C())
    assert rep.call_rate == 1.0 and rep.qc_pass_rate == 0.5
