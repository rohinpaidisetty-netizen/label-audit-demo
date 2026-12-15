"""The six label checks."""

from collections import Counter
from dataclasses import dataclass

from label_audit.checks import (
    duplicate,
    letter_mic,
    no_edition,
    old_edition,
    record_format,
    swap,
)
from label_audit.checks.common import Flag, Table, status
from label_audit.checks.swap import GroupSummary
from label_audit.records import Record

CHECK_CODES = (
    letter_mic.CODE,
    no_edition.CODE,
    old_edition.CODE,
    swap.CODE,
    duplicate.CODE,
    record_format.CODE,
)


@dataclass
class RunResult:
    flags: list[Flag]
    summaries: list[GroupSummary]
    status_counts: Counter
    n_records: int
    # C7 unit summaries, or None when C7 was not run.
    c7: list | None = None
    # Edition timeline units, or None when no record has a readable test_year.
    timeline: list | None = None

    @property
    def n_records_flagged(self) -> int:
        """Records with at least one flag row (one record can get several)."""
        return len({f.record_id for f in self.flags})


def run_all(records: list[Record], table: Table) -> RunResult:
    summaries = swap.summarise(records, table)
    flags = (
        letter_mic.check(records, table)
        + no_edition.check(records, table)
        + old_edition.check(records, table)
        + swap.flags_from(summaries)
        + duplicate.check(records, table)
        + record_format.check(records, table)
    )
    counts = Counter(status(r, table) for r in records)
    return RunResult(flags, summaries, counts, len(records))
