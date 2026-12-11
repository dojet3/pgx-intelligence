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


def run_chain(toy, rows, bed=True, profile=None, fmt="GT:GQ:DP"):
    """rows: VCF body lines (after CHROM..INFO). Returns (targets for TOY, matcher result)."""
    tmp, fa, defs, bedfile = toy
    hdr = f"##fileformat=VCFv4.2\n##contig=<ID=chr1,length={len(SEQ)}>\n{FMT}"
    hdr += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    body = "\n".join(r if r.count("\t") >= 9 else f"{r}\t{fmt}" for r in rows)
    plain = tmp / "in.vcf"
    plain.write_text(hdr + body.replace("{F}", fmt) + "\n")
    gz = tmp / "in.vcf.gz"
    pysam.tabix_compress(str(plain), str(gz), force=True)
    pysam.tabix_index(str(gz), preset="vcf", force=True)
    norm = normalize_vcf(gz, str(fa), tmp / "norm.vcf.gz", "S1")
    assert norm.ref_mismatches == 0
    cfg = QCConfig.from_yaml(Path(__file__).resolve().parents[2] / "config/quality.yaml", profile)
    run_qc(tmp / "norm.vcf.gz", tmp / "qc.vcf.gz", "S1", cfg)
    t = extract_targets(tmp / "qc.vcf.gz", "S1", defs, ["TOY"], bedfile if bed else None, tmp / "t.vcf.gz")
    return t.genes["TOY"], match_gene(GeneDefinition(TRANSLATION, PHENO), t.genes["TOY"])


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
