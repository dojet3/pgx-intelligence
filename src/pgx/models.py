"""Data contracts shared between pipeline stages.

Every stage returns a Pydantic model that is serialised to JSON in the output
folder, so each stage can be inspected and tested on its own.
"""
from __future__ import annotations

from enum import StrEnum

from pydantic import BaseModel, Field


class Status(StrEnum):
    PASS = "PASS"  # noqa: S105 - QC status, not a password
    WARN = "WARN"
    FAIL = "FAIL"


class Issue(BaseModel):
    level: Status
    code: str                 # stable machine-readable code, e.g. "BUILD_MISMATCH"
    message: str              # human-readable explanation


class IngestionReport(BaseModel):
    """Output of stage 1: what the input file is and whether we can trust it."""

    input_path: str
    sample_id: str | None = None
    samples_in_file: list[str] = Field(default_factory=list)

    genome_build: str | None = None          # GRCh38 / GRCh37 / None
    build_evidence: str | None = None        # how we decided (contig length, header text...)
    chrom_style: str | None = None           # "chr" (chr1) or "plain" (1)

    is_gvcf: bool = False
    is_indexed: bool = False
    format_fields: list[str] = Field(default_factory=list)
    info_fields: list[str] = Field(default_factory=list)
    filters_defined: list[str] = Field(default_factory=list)

    records_scanned: int = 0
    scan_complete: bool = False              # False when we stopped at max_records
    variant_types: dict[str, int] = Field(default_factory=dict)
    filter_counts: dict[str, int] = Field(default_factory=dict)
    genotype_counts: dict[str, int] = Field(default_factory=dict)
    phased_genotypes: int = 0

    issues: list[Issue] = Field(default_factory=list)
    validation_status: Status = Status.PASS

    def add(self, level: Status, code: str, message: str) -> None:
        _add_issue(self, level, code, message)


def _add_issue(report, level: Status, code: str, message: str) -> None:
    report.issues.append(Issue(level=level, code=code, message=message))
    # status only ever gets worse: PASS -> WARN -> FAIL
    order = [Status.PASS, Status.WARN, Status.FAIL]
    if order.index(level) > order.index(report.validation_status):
        report.validation_status = level


class NormalizationReport(BaseModel):
    """Output of stage 2: what normalisation changed, record by record class."""

    input_path: str
    output_path: str
    reference: str
    tool_version: str | None = None

    records_in: int = 0
    records_out: int = 0
    multiallelic_sites: int = 0          # input records with >1 ALT
    split_records: int = 0               # output records produced by splitting
    realigned_records: int = 0           # biallelic records whose POS/REF/ALT changed
    het_alt_sites: int = 0               # sample carries two different ALTs (e.g. 1/2)
    ref_mismatches: int = 0
    ref_mismatch_examples: list[str] = Field(default_factory=list)

    issues: list[Issue] = Field(default_factory=list)
    validation_status: Status = Status.PASS

    def add(self, level: Status, code: str, message: str) -> None:
        _add_issue(self, level, code, message)
