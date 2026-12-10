"""Stage 2 unit tests on a 28 bp toy genome.

Real HG001 / 1000G inputs come out of GATK already left-aligned, so the
realignment path never fires on them; this test proves it works.

chr1:  GCGCGCGCGC T AAAAAA G CGCGCGCGCG
pos:   1........10 11 12-17 18 19......28
"""
import pysam

from pgx.normalization import normalize_vcf
from pgx.models import Status

SEQ = "GCGCGCGCGC" + "T" + "AAAAAA" + "G" + "CGCGCGCGCG"


def _setup(tmp_path):
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{SEQ}\n")
    pysam.faidx(str(fa))
    rows = [
        "chr1\t16\t.\tAA\tA\t50\tPASS\t.\tGT\t0/1",       # right-shifted deletion of one A
        "chr1\t20\t.\tG\tA,T\t50\tPASS\t.\tGT\t1/2",      # multiallelic, het-alt
        "chr1\t21\t.\tA\tT\t50\tPASS\t.\tGT\t0/1",        # REF wrong: genome has C at 21
    ]
    hdr = ["##fileformat=VCFv4.2", f"##contig=<ID=chr1,length={len(SEQ)}>",
           '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"]
    vcf = tmp_path / "in.vcf"
    vcf.write_text("\n".join(hdr + rows) + "\n")
    gz = tmp_path / "in.vcf.gz"
    pysam.tabix_compress(str(vcf), str(gz))
    pysam.tabix_index(str(gz), preset="vcf")
    return gz, fa


def test_normalization(tmp_path):
    gz, fa = _setup(tmp_path)
    out = tmp_path / "norm.vcf.gz"
    r = normalize_vcf(gz, str(fa), out)

    assert r.records_in == 3 and r.records_out == 4
    assert r.multiallelic_sites == 1 and r.split_records == 2
    assert r.realigned_records == 1
    assert r.het_alt_sites == 1
    assert r.ref_mismatches == 1 and r.validation_status == Status.FAIL

    recs = {(x.pos, x.ref, x.alts[0]): x for x in pysam.VariantFile(str(out))}
    # deletion moved to the left edge of the A-run, anchored on T at pos 11
    assert (11, "TA", "T") in recs
    # split records carry the original genotype and the het-alt flag
    for alt in ("A", "T"):
        rec = recs[(20, "G", alt)]
        assert rec.info["ORIG_GT"] == "1/2" and rec.info["HET_ALT"]
