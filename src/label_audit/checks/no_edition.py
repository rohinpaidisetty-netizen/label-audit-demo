"""C2 NO_EDITION: no edition of the standard allows this letter for this MIC."""

from label_audit.checks.common import (
    Flag,
    Table,
    checkable,
    effective_standard,
    flag,
    interpret_all,
    join_letters,
    letter_possible,
    row_categories,
    submitted_letter,
)
from label_audit.records import Record

CODE = "C2_NO_EDITION"


def check(records: list[Record], table: Table) -> list[Flag]:
    """Flag a letter outside the possible categories of every edition.

    Uses the named standard, or EUCAST when none is named. An edition where
    a censored MIC could be anything rules nothing out.
    """
    flags = []
    for rec in records:
        if not checkable(rec, table):
            continue
        standard = effective_standard(rec, table)
        rows = table.editions(standard, rec.drug, rec.organism)
        readings = [
            (r, row_categories(i.possible, r, table))
            for r, i in interpret_all(rec, rows)
        ]
        letter = submitted_letter(rec, table)
        if not readings or any(letter_possible(letter, p) for _, p in readings):
            continue
        detail = ", ".join(f"{r.version} gives {join_letters(p)}" for r, p in readings)
        flags.append(
            flag(
                rec,
                CODE,
                join_letters(set().union(*(p for _, p in readings))),
                standard,
                ";".join(r.version for r, _ in readings),
                f"no {standard} edition in the table allows {rec.letter_raw!r} for "
                f"MIC {rec.mic_raw!r} ({detail})",
            )
        )
    return flags
