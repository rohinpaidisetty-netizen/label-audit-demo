"""C3 OLD_EDITION (info): the letter fits an older edition but not the newest."""

from label_audit.breakpoints import interpret
from label_audit.checks.common import (
    Flag,
    Table,
    checkable,
    effective_standard,
    flag,
    letters_match,
    row_category,
    submitted_letter,
)
from label_audit.records import Record

CODE = "C3_OLD_EDITION"


def check(records: list[Record], table: Table) -> list[Flag]:
    flags = []
    for rec in records:
        if not checkable(rec, table):
            continue
        standard = effective_standard(rec, table)
        rows = table.editions(standard, rec.drug, rec.organism)
        if len(rows) < 2:
            continue
        newest = rows[-1]
        letter = submitted_letter(rec, table)
        implied = row_category(interpret(rec.mic, newest).category, newest, table)
        if implied is None or letters_match(letter, implied):
            continue
        older = [
            r.version
            for r in rows[:-1]
            if (c := row_category(interpret(rec.mic, r).category, r, table))
            and letters_match(letter, c)
        ]
        if not older:
            continue
        flags.append(
            flag(
                rec,
                CODE,
                implied,
                standard,
                newest.version,
                f"{rec.letter_raw!r} matches {standard} {', '.join(older)} but "
                f"{newest.version} gives {implied}",
                level="info",
            )
        )
    return flags
