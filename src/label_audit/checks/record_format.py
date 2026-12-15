"""C6 FORMAT: MIC unparseable, drug missing, letter missing or not checkable,
or test_year unreadable."""

from label_audit.checks.common import Flag, Table, effective_standard, flag, skip_reason
from label_audit.records import Record

CODE = "C6_FORMAT"


def problems(rec: Record) -> list[str]:
    found = []
    if rec.mic is None:
        found.append(f"MIC {rec.mic_raw!r} cannot be parsed")
    if rec.drug == "":
        found.append("drug is missing")
    if rec.letter_raw == "":
        found.append("letter is missing")
    elif rec.letter is None:
        found.append(f"letter {rec.letter_raw!r} is not S, I, R or NS")
    if rec.test_year_unreadable:
        found.append("unreadable test_year")
    return found


def check(records: list[Record], table: Table) -> list[Flag]:
    flags = []
    for rec in records:
        if skip_reason(rec, table) is not None:
            continue
        for reason in problems(rec):
            flags.append(
                flag(rec, CODE, "", effective_standard(rec, table),
                     rec.standard_version, reason)
            )
    return flags
