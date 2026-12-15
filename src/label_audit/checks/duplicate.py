"""C5 DUPLICATE: one biosample and drug with more than one letter or MIC.

Duplicates need no breakpoints, so C5 does not depend on the breakpoint table.
"""

from label_audit.checks.common import (
    Flag,
    Table,
    data_skip_reason,
    effective_standard,
    flag,
)
from label_audit.mic import snap
from label_audit.records import Record

CODE = "C5_DUPLICATE"


def _reading(rec: Record) -> tuple:
    # Snap so that 0.06 and 0.0625 count as the same dilution step.
    mic = (rec.mic.sign, snap(rec.mic.value)) if rec.mic else ("raw", rec.mic_raw)
    return (rec.letter or rec.letter_raw.casefold(), mic)


def check(records: list[Record], table: Table) -> list[Flag]:
    groups: dict[tuple, list[Record]] = {}
    for rec in records:
        if rec.biosample == "" or rec.drug == "" or data_skip_reason(rec) is not None:
            continue
        groups.setdefault((rec.biosample, rec.drug.casefold()), []).append(rec)

    flags = []
    for (biosample, _), group in groups.items():
        if len({_reading(r) for r in group}) < 2:
            continue
        ids = ", ".join(r.record_id for r in group)
        for rec in group:
            flags.append(
                flag(
                    rec,
                    CODE,
                    "",
                    effective_standard(rec, table),
                    rec.standard_version,
                    f"{biosample} has {len(group)} records for {rec.drug} "
                    f"with different letters or MICs ({ids})",
                )
            )
    return flags
