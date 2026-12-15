"""C1 LETTER_MIC: the letter is impossible under the named standard and version."""

from label_audit.breakpoints import interpret
from label_audit.checks.common import (
    Flag,
    Table,
    checkable,
    flag,
    join_letters,
    letter_possible,
    row_categories,
    submitted_letter,
)
from label_audit.records import Record

CODE = "C1_LETTER_MIC"


def check(records: list[Record], table: Table) -> list[Flag]:
    """Flag a letter outside the categories the MIC could fall in.

    A censored MIC that could be I or R still rules out S.
    """
    flags = []
    for rec in records:
        if not (rec.standard and rec.standard_version and checkable(rec, table)):
            continue
        row = table.edition(rec.standard, rec.standard_version, rec.drug, rec.organism)
        if row is None:
            continue
        possible = row_categories(interpret(rec.mic, row).possible, row, table)
        if letter_possible(submitted_letter(rec, table), possible):
            continue
        implied = join_letters(possible)
        verb = "reads" if len(possible) == 1 else "can only read"
        flags.append(
            flag(
                rec,
                CODE,
                implied,
                row.standard,
                row.version,
                f"{row.standard} {row.version} {verb} MIC {rec.mic_raw!r} as "
                f"{' or '.join(implied.split('/'))}, submitted {rec.letter_raw!r}",
            )
        )
    return flags
