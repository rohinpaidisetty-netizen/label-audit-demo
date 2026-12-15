"""C4 SWAP: a bioproject and drug whose S and R labels look exchanged."""

from dataclasses import dataclass, field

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

CODE = "C4_SWAP"

# Fixed on 2026-11-27 before any real-data run. These must not be tuned on
# real data.
SWAP_MIN_N = 20
SWAP_MAX_AGREEMENT = 0.20
SWAP_MIN_SWAPPED_AGREEMENT = 0.90

THRESHOLDS = {
    "min_n": SWAP_MIN_N,
    "max_agreement": SWAP_MAX_AGREEMENT,
    "min_swapped_agreement": SWAP_MIN_SWAPPED_AGREEMENT,
}

_SWAP = {"S": "R", "R": "S"}


@dataclass
class GroupSummary:
    bioproject: str
    drug: str
    n: int = 0
    n_decidable: int = 0
    agreement: float | None = None
    swapped_agreement: float | None = None
    result: str = "too few"
    # (submitted letter, implied S/I/R) -> count, decidable records only
    cells: dict = field(default_factory=dict)
    # (record, row, implied letter, letter to match) for decidable records
    decided: list = field(default_factory=list)


def swap_letter(letter: str) -> str:
    return _SWAP.get(letter, letter)


def implied_for(rec: Record, table: Table):
    """Row and implied letter used for C4.

    Uses the named standard and version when that edition is in the table,
    otherwise the newest edition of the record's standard (EUCAST if none).
    The implied letter is SDD instead of I in strict SDD mapping when the row
    marks its middle category SDD.
    """
    standard = effective_standard(rec, table)
    row = None
    if rec.standard and rec.standard_version:
        row = table.edition(standard, rec.standard_version, rec.drug, rec.organism)
    if row is None:
        rows = table.editions(standard, rec.drug, rec.organism)
        row = rows[-1] if rows else None
    if row is None:
        return None, None
    return row, row_category(interpret(rec.mic, row).category, row, table)


def summarise(records: list[Record], table: Table) -> list[GroupSummary]:
    groups: dict[tuple, GroupSummary] = {}
    for rec in records:
        key = (rec.bioproject, rec.drug.casefold())
        g = groups.get(key)
        if g is None:
            g = groups[key] = GroupSummary(rec.bioproject, rec.drug)
        g.n += 1
        if not checkable(rec, table):
            continue
        row, implied = implied_for(rec, table)
        if implied is None:
            continue
        g.decided.append((rec, row, implied, submitted_letter(rec, table)))
        cell = (rec.letter, "I" if implied == "SDD" else implied)
        g.cells[cell] = g.cells.get(cell, 0) + 1

    for g in groups.values():
        g.n_decidable = len(g.decided)
        if g.n_decidable == 0:
            continue
        g.agreement = sum(
            letters_match(letter, i) for _, _, i, letter in g.decided
        ) / g.n_decidable
        g.swapped_agreement = sum(
            letters_match(swap_letter(letter), i) for _, _, i, letter in g.decided
        ) / g.n_decidable
        if g.n_decidable < SWAP_MIN_N:
            g.result = "too few"
        elif (
            g.agreement <= SWAP_MAX_AGREEMENT
            and g.swapped_agreement >= SWAP_MIN_SWAPPED_AGREEMENT
        ):
            g.result = "flagged"
        else:
            g.result = "not flagged"
    return sorted(groups.values(), key=lambda g: (g.bioproject, g.drug.casefold()))


def flags_from(summaries: list[GroupSummary]) -> list[Flag]:
    flags = []
    for g in summaries:
        if g.result != "flagged":
            continue
        for rec, row, implied, letter in g.decided:
            if letters_match(letter, implied):
                continue
            if not letters_match(swap_letter(letter), implied):
                continue
            flags.append(
                flag(
                    rec,
                    CODE,
                    implied,
                    row.standard,
                    row.version,
                    f"{g.bioproject} {g.drug}: agreement {g.agreement:.2f}, "
                    f"swapped agreement {g.swapped_agreement:.2f}, "
                    f"n={g.n_decidable}",
                )
            )
    return flags


def check(records: list[Record], table: Table) -> list[Flag]:
    return flags_from(summarise(records, table))
