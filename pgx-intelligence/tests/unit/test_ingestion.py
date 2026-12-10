"""Stage 1 unit tests. Tiny inline VCFs exercise the failure modes that real
data rarely shows (wrong build, missing sample, sites-only file)."""
from pgx.ingestion import validate_vcf
from pgx.models import Status

GRCH38_CHR1 = "##contig=<ID=chr1,length=248956422>"
GRCH37_CHR1 = "##contig=<ID=1,length=249250621>"


def _vcf(tmp_path, contig_line, samples=("S1",), fmt=True, rows=None):
    hdr = ["##fileformat=VCFv4.2", contig_line,
           '##FILTER=<ID=PASS,Description="All filters passed">']
    if fmt:
        hdr += ['##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
                '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">']
    cols = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    if samples:
        cols += "\tFORMAT\t" + "\t".join(samples)
    chrom = "chr1" if "chr1" in contig_line else "1"
    rows = rows or [f"{chrom}\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:30",
                    f"{chrom}\t200\t.\tAT\tA\t50\tPASS\t.\tGT:DP\t1|1:25"]
    if not samples:
        rows = ["\t".join(r.split("\t")[:8]) for r in rows]
    p = tmp_path / "t.vcf"
    p.write_text("\n".join(hdr + [cols] + rows) + "\n")
    return p


def test_valid_grch38(tmp_path):
    r = validate_vcf(_vcf(tmp_path, GRCH38_CHR1))
    assert r.genome_build == "GRCh38" and r.chrom_style == "chr"
    assert r.validation_status == Status.WARN          # warns: not indexed, variant-only
    assert r.variant_types == {"SNV": 1, "indel": 1}
    assert r.genotype_counts == {"het": 1, "hom_alt": 1}
    assert r.phased_genotypes == 1 and r.scan_complete


def test_build_mismatch_fails(tmp_path):
    r = validate_vcf(_vcf(tmp_path, GRCH37_CHR1))
    assert r.genome_build == "GRCh37"
    assert any(i.code == "BUILD_MISMATCH" for i in r.issues)
    assert r.validation_status == Status.FAIL


def test_sample_not_found(tmp_path):
    r = validate_vcf(_vcf(tmp_path, GRCH38_CHR1), sample_id="NOPE")
    assert r.validation_status == Status.FAIL


def test_multisample_requires_sample(tmp_path):
    rows = ["chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0"]
    r = validate_vcf(_vcf(tmp_path, GRCH38_CHR1, samples=("A", "B"), rows=rows))
    assert any(i.code == "SAMPLE_AMBIGUOUS" for i in r.issues)


def test_sites_only_fails(tmp_path):
    r = validate_vcf(_vcf(tmp_path, GRCH38_CHR1, samples=(), fmt=False))
    assert any(i.code == "NO_SAMPLES" for i in r.issues)


def test_variant_only_warning_is_raised(tmp_path):
    r = validate_vcf(_vcf(tmp_path, GRCH38_CHR1))
    assert any(i.code == "VARIANT_ONLY_VCF" for i in r.issues)


def test_missing_file():
    r = validate_vcf("/nonexistent.vcf.gz")
    assert r.validation_status == Status.FAIL
