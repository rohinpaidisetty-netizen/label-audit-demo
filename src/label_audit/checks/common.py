"""Shared pieces for the label checks."""

import re
from dataclasses import astuple, dataclass, fields

from label_audit.breakpoints import BreakpointRow, Interpretation, interpret
from label_audit.records import KNOWN_STANDARDS, Record

DEFAULT_STANDARD = "EUCAST"
BLANK_STANDARD_CHOICES = ("eucast", "skip")
SDD_MAPPING_CHOICES = ("as-i", "strict")
NO_STANDARD = "no standard recorded"
# SDD only appears in strict SDD mapping.
LETTER_ORDER = ("S", "I", "SDD", "R", "NS")
# The categories NS stands for. SDD is a middle category, like I.
_NOT_S = ("I", "SDD", "R")


@dataclass(frozen=True)
class Flag:
    record_id: str
    bioproject: str
    drug: str
    check: str
    level: str
    submitted_letter: str
    mic: str
    implied_letter: str
    standard: str
    version: str
    reason: str
    standard_recorded: str

    def as_row(self) -> tuple:
        return astuple(self)


FLAG_COLUMNS = tuple(f.name for f in fields(Flag))


def flag(record: Record, check: str, implied: str, standard: str, version: str,
         reason: str, level: str = "flag") -> Flag:
    return Flag(
        record_id=record.record_id,
        bioproject=record.bioproject,
        drug=record.drug,
        check=check,
        level=level,
        submitted_letter=record.letter_raw,
        mic=record.mic_raw,
        implied_letter=implied,
        standard=standard,
        version=version,
        reason=reason,
        standard_recorded=record.standard,
    )


def version_key(version: str) -> tuple:
    """Natural sort key, so "15.0" sorts after "9.0"."""
    parts = re.split(r"(\d+)", version.strip().lower())
    return tuple((0, int(p)) if p.isdigit() else (1, p) for p in parts if p != "")


def _fold(text: str) -> str:
    return text.strip().casefold()


class Table:
    """Breakpoint rows indexed by standard, drug and organism group.

    blank_standard says what to do with a record that names no standard:
    "eucast" reads it with EUCAST, "skip" leaves it not checkable.

    sdd_mapping says how SDD letters are matched. "as-i" treats SDD as I.
    "strict" keeps them apart: a submitted SDD matches only a middle category
    the breakpoint row marks SDD, and a submitted I only one marked I.
    """

    def __init__(self, rows: list[BreakpointRow], blank_standard: str = "eucast",
                 sdd_mapping: str = "as-i"):
        if blank_standard not in BLANK_STANDARD_CHOICES:
            raise ValueError(f"blank_standard must be one of {BLANK_STANDARD_CHOICES}")
        if sdd_mapping not in SDD_MAPPING_CHOICES:
            raise ValueError(f"sdd_mapping must be one of {SDD_MAPPING_CHOICES}")
        self.blank_standard = blank_standard
        self.sdd_mapping = sdd_mapping
        self.rows = list(rows)
        self.standards = {r.standard for r in self.rows}
        index: dict[tuple, list[BreakpointRow]] = {}
        for r in self.rows:
            key = (r.standard, _fold(r.drug), _fold(r.organism_group))
            index.setdefault(key, []).append(r)
        self._index = {
            k: sorted(v, key=lambda r: version_key(r.version)) for k, v in index.items()
        }

    def has_standard(self, standard: str) -> bool:
        return standard in self.standards

    def editions(self, standard: str, drug: str, organism: str) -> list[BreakpointRow]:
        """Rows for one standard, drug and organism, oldest edition first."""
        return self._index.get((standard, _fold(drug), _fold(organism)), [])

    def edition(self, standard: str, version: str, drug: str,
                organism: str) -> BreakpointRow | None:
        for r in self.editions(standard, drug, organism):
            if r.version == version.strip():
                return r
        return None

    def versions_loaded(self) -> list[dict]:
        pairs = {(r.standard, r.version) for r in self.rows}
        return [
            {"standard": s, "version": v}
            for s, v in sorted(pairs, key=lambda p: (p[0], version_key(p[1])))
        ]


def effective_standard(record: Record, table: Table) -> str:
    """The standard named on the record.

    When none is named: EUCAST, or blank if the table skips such records.
    """
    if record.standard:
        return record.standard
    return DEFAULT_STANDARD if table.blank_standard == "eucast" else ""


def submitted_letter(record: Record, table: Table) -> str | None:
    """The letter to match: SDD for an SDD letter in strict mode, else letter."""
    if table.sdd_mapping == "strict" and record.sdd:
        return "SDD"
    return record.letter


def row_category(category: str | None, row: BreakpointRow, table: Table) -> str | None:
    """A category from interpret(), with I renamed to SDD in strict mode when
    the row marks its middle category SDD."""
    if category == "I" and table.sdd_mapping == "strict":
        return row.middle_category
    return category


def row_categories(possible, row: BreakpointRow, table: Table) -> frozenset:
    """row_category() applied to a set of possible categories."""
    return frozenset(row_category(c, row, table) for c in possible)


def letters_match(submitted: str, implied: str) -> bool:
    """NS matches I, SDD or R; otherwise the letters must be equal."""
    if submitted == "NS":
        return implied in _NOT_S
    return submitted == implied


def letter_possible(submitted: str, possible) -> bool:
    """Whether a submitted letter fits a set of possible categories.

    NS fits when I, SDD or R is possible.
    """
    if submitted == "NS":
        return bool(set(_NOT_S) & set(possible))
    return submitted in possible


def data_skip_reason(record: Record) -> str | None:
    """A problem with the record itself that rules out every check, or None.

    Unlike skip_reason, this ignores the breakpoint table, so C5 DUPLICATE
    can use it on its own.
    """
    if record.standard and record.standard not in KNOWN_STANDARDS:
        return "unrecognised standard"
    if not record.has_mic:
        return "no MIC"
    if record.letter_not_defined:
        return "letter not defined"
    return None


def skip_reason(record: Record, table: Table) -> str | None:
    """Why a record is not checkable, or None if the checks apply.

    These records are counted as not checkable. Only C5 DUPLICATE still looks
    at records whose sole problem is the breakpoint table or a missing
    standard.
    """
    if record.standard and record.standard not in KNOWN_STANDARDS:
        return "unrecognised standard"
    if not record.standard and table.blank_standard == "skip":
        return NO_STANDARD
    standard = effective_standard(record, table)
    if not table.has_standard(standard):
        return f"no {standard} rows in breakpoint table"
    return data_skip_reason(record)


def has_format_problem(record: Record) -> bool:
    return record.mic is None or record.drug == "" or record.letter is None


def status(record: Record, table: Table) -> str:
    """One status per record for the run totals."""
    reason = skip_reason(record, table)
    if reason is not None:
        return reason
    if has_format_problem(record):
        return "format problem"
    if not table.editions(effective_standard(record, table), record.drug, record.organism):
        return "no breakpoint for this organism and drug"
    return "checkable"


def checkable(record: Record, table: Table) -> bool:
    return status(record, table) == "checkable"


def interpret_all(record: Record, rows: list[BreakpointRow]) -> list[tuple[BreakpointRow, Interpretation]]:
    return [(r, interpret(record.mic, r)) for r in rows]


def join_letters(letters) -> str:
    present = set(letters)
    return "/".join(x for x in LETTER_ORDER if x in present)
