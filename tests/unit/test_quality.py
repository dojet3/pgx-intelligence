"""Stage 3 rule engine on hand-built records."""
import pysam

from pgx.quality import QCConfig, evaluate, headline, run_qc

HDR = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FILTER=<ID=PASS,Description="ok">
##FILTER=<ID=VQSR,Description="failed VQSR">
##INFO=<ID=HET_ALT,Number=0,Type=Flag,Description="het-alt">
##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
"""
ROWS = [
    "chr1\t10\t.\tA\tG\t100\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15",   # PASS
    "chr1\t20\t.\tA\tG\t100\tVQSR\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15",   # FILTERED
    "chr1\t30\t.\tA\tG\t10\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15",    # LOW_QUALITY
    "chr1\t40\t.\tA\tG\t100\tPASS\t.\tGT:DP:GQ:AD\t0/1:5:10:3,2",      # LOW_GQ (+ depth)
    "chr1\t50\t.\tA\tG\t100\tPASS\t.\tGT:DP:GQ:AD\t0/1:40:99:36,4",    # ALLELE_IMBALANCE
    "chr1\t60\t.\tA\t*\t100\tPASS\t.\tGT:DP:GQ:AD\t0/1:40:99:20,20",   # UNSUPPORTED
    "chr1\t70\t.\tA\tG\t100\tPASS\t.\tGT:DP:GQ:AD\t./.:0:0:0,0",       # NO_CALL
    "chr1\t80\t.\tA\tG\t100\tPASS\tHET_ALT\tGT:DP:GQ:AD\t1/0:40:99:0,20",  # het-alt: AB skipped
    "chr1\t90\t.\tA\tG\t5\tPASS\t.\tGT:DP:GQ:AD\t0/0:30:60:30,0",      # hom-ref: QUAL not applied
]
EXPECTED = ["PASS", "FILTERED", "LOW_QUALITY", "LOW_GQ", "ALLELE_IMBALANCE", "UNSUPPORTED",
            "NO_CALL", "PASS", "PASS"]


def _vcf(tmp_path):
    p = tmp_path / "qc_in.vcf"
    p.write_text(HDR + "\n".join(ROWS) + "\n")
    gz = tmp_path / "qc_in.vcf.gz"
    pysam.tabix_compress(str(p), str(gz))
    pysam.tabix_index(str(gz), preset="vcf")
    return gz


def test_rules(tmp_path):
    cfg = QCConfig()
    with pysam.VariantFile(str(_vcf(tmp_path))) as v:
        got = [headline(evaluate(r, "S1", cfg)) for r in v]
    assert got == EXPECTED


def test_low_gq_also_reports_depth(tmp_path):
    with pysam.VariantFile(str(_vcf(tmp_path))) as v:
        rec = [r for r in v if r.pos == 40][0]
        assert set(evaluate(rec, "S1", QCConfig())) == {"LOW_GQ", "INSUFFICIENT_DEPTH"}


def test_run_qc_keeps_every_record(tmp_path):
    out = tmp_path / "qc.vcf.gz"
    rep = run_qc(_vcf(tmp_path), out, "S1", QCConfig(), tmp_path / "rejected.tsv")
    assert rep.records == len(ROWS)
    with pysam.VariantFile(str(out)) as v:
        assert [r.info["QC_STATUS"] for r in v] == EXPECTED
    rejected = (tmp_path / "rejected.tsv").read_text().splitlines()
    assert len(rejected) - 1 == 5          # non-ref genotypes that failed (incl. UNSUPPORTED)
