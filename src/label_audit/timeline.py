"""Which breakpoint edition a group's letters follow in each time period.

Records with a readable test_year are binned into periods of N years. For
each unit (group, period, effective standard, organism, drug) the editions
that admit every submitted letter are found, with the same logic as C2.
Editions with identical breakpoints form one regime, and with edition dates
each regime is placed in time to give a verdict.
"""

import csv
import re
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path

from label_audit.breakpoints import BreakpointRow
from label_audit.checks.common import (
    Table,
    checkable,
    effective_standard,
    interpret_all,
    letter_possible,
    row_categories,
    submitted_letter,
)
from label_audit.records import Record

DEFAULT_PERIOD_YEARS = 3
DEFAULT_PERIOD_START = 2008
VERDICTS = ("CURRENT", "BEHIND", "AHEAD", "NARROWED", "MIXED", "NO_FIT", "UNDECIDED")
COLUMNS = (
    "group",
    "period",
    "standard",
    "organism",
    "drug",
    "n_records",
    "n_discriminating",
    "n_no_edition",
    "consistent_editions",
    "best_editions",
    "best_share",
    "in_force",
    "verdict",
    "reason",
)
DATE_COLUMNS = ("standard", "version", "effective_date")


class EditionDatesError(ValueError):
    """Raised when an edition dates file is unusable or lacks a needed date."""


def load_edition_dates(path: str | Path) -> dict[tuple[str, str], date]:
    """Read a standard,version,effective_date CSV into {(standard, version): date}."""
    path = Path(path)
    try:
        handle = path.open(newline="", encoding="utf-8-sig")
    except OSError as exc:
        raise EditionDatesError(f"{path}: cannot open: {exc.strerror}") from None
    dates: dict[tuple[str, str], date] = {}
    with handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise EditionDatesError(f"{path}: file is empty")
        missing = [c for c in DATE_COLUMNS if c not in reader.fieldnames]
        if missing:
            raise EditionDatesError(f"{path}: missing columns: {', '.join(missing)}")
        for row in reader:
            where = f"{path}:{reader.line_num}"
            if None in row or any(row[c] is None for c in DATE_COLUMNS):
                raise EditionDatesError(f"{where}: wrong number of fields")
            standard = row["standard"].strip().upper()
            version = row["version"].strip()
            text = row["effective_date"].strip()
            if standard == "" or version == "":
                raise EditionDatesError(f"{where}: standard and version are required")
            try:
                if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", text):
                    raise ValueError
                when = date.fromisoformat(text)
            except ValueError:
                raise EditionDatesError(
                    f"{where}: effective_date must be YYYY-MM-DD, got {text!r}"
                ) from None
            if (standard, version) in dates:
                raise EditionDatesError(
                    f"{where}: {standard} {version} is listed twice"
                )
            dates[(standard, version)] = when
    return dates


def period_bounds(year: int, start: int, years: int) -> tuple[int, int]:
    """The first and last year of the period holding year."""
    low = start + ((year - start) // years) * years
    return low, low + years - 1


def regimes(rows: list[BreakpointRow]) -> list[list[BreakpointRow]]:
    """Consecutive editions with identical breakpoints, in table order."""
    out: list[list[BreakpointRow]] = []
    for row in rows:
        key = (row.s_le, row.r_gt, row.r_ge, row.middle_category)
        last = out[-1][-1] if out else None
        if last is not None and (last.s_le, last.r_gt, last.r_ge,
                                 last.middle_category) == key:
            out[-1].append(row)
        else:
            out.append([row])
    return out


def admitting(record: Record, rows: list[BreakpointRow], table: Table) -> frozenset:
    """Versions whose possible categories admit the submitted letter (as C2)."""
    letter = submitted_letter(record, table)
    return frozenset(
        r.version
        for r, i in interpret_all(record, rows)
        if letter_possible(letter, row_categories(i.possible, r, table))
    )


@dataclass
class Unit:
    group: str
    period: str
    standard: str
    organism: str
    drug: str
    rows: list[BreakpointRow]
    first_year: int
    last_year: int
    records: list[Record] = field(default_factory=list)
    n_discriminating: int = 0
    n_no_edition: int = 0
    consistent: list[str] = field(default_factory=list)
    best: list[str] = field(default_factory=list)
    best_share: float | None = None
    in_force: list[list[str]] = field(default_factory=list)
    verdict: str = ""
    reason: str = ""

    @property
    def n_records(self) -> int:
        return len(self.records)

    def as_row(self) -> tuple:
        return (
            self.group,
            self.period,
            self.standard,
            self.organism,
            self.drug,
            self.n_records,
            self.n_discriminating,
            self.n_no_edition,
            ";".join(self.consistent),
            ";".join(self.best),
            "" if self.best_share is None else f"{self.best_share:.4f}",
            " | ".join(";".join(r) for r in self.in_force),
            self.verdict,
            self.reason,
        )


def _units(records: list[Record], table: Table, start: int, years: int) -> list[Unit]:
    units: dict[tuple, Unit] = {}
    for rec in records:
        if rec.test_year is None or not checkable(rec, table):
            continue
        standard = effective_standard(rec, table)
        low, high = period_bounds(rec.test_year, start, years)
        key = (rec.bioproject, low, standard, rec.organism, rec.drug)
        if key not in units:
            units[key] = Unit(
                group=rec.bioproject,
                period=f"{low}-{high}",
                standard=standard,
                organism=rec.organism,
                drug=rec.drug,
                rows=table.editions(standard, rec.drug, rec.organism),
                first_year=low,
                last_year=high,
            )
        units[key].records.append(rec)
    return [units[k] for k in sorted(units)]


def _check_dates(units: list[Unit], dates: dict) -> None:
    """Every edition a unit uses has a date, and dates never go down in
    table order."""
    missing = sorted(
        {(r.standard, r.version) for u in units for r in u.rows} - set(dates),
    )
    if missing:
        names = ", ".join(f"{s} {v}" for s, v in missing)
        raise EditionDatesError(f"edition dates missing for: {names}")
    seen = set()
    for unit in units:
        key = (unit.standard, unit.organism.casefold(), unit.drug.casefold())
        if key in seen:
            continue
        seen.add(key)
        for before, after in zip(unit.rows, unit.rows[1:]):
            first = dates[(before.standard, before.version)]
            second = dates[(after.standard, after.version)]
            if second < first:
                raise EditionDatesError(
                    f"{unit.standard} edition dates are out of order for "
                    f"{unit.organism}, {unit.drug}: {after.version} ({second}) "
                    f"comes after {before.version} ({first}) in the table"
                )


def _names(versions) -> str:
    return ", ".join(versions)


def _judge(unit: Unit, table: Table, dates: dict | None) -> None:
    versions = [r.version for r in unit.rows]
    every = frozenset(versions)
    every_set = [admitting(rec, unit.rows, table) for rec in unit.records]
    # Records that fit no edition already get C2; they are left out of
    # consistent and best so they cannot hide what the other letters follow.
    sets = [s for s in every_set if s]
    unit.n_no_edition = len(every_set) - len(sets)
    unit.n_discriminating = sum(1 for s in sets if s != every)
    consistent = frozenset.intersection(*sets) if sets else frozenset()
    unit.consistent = [v for v in versions if v in consistent]

    placed = []
    if dates is not None:
        groups = regimes(unit.rows)
        starts = [min(dates[(r.standard, r.version)] for r in g) for g in groups]
        p_start = date(unit.first_year, 1, 1)
        p_end = date(unit.last_year, 12, 31)
        for i, g in enumerate(groups):
            begin = starts[i]
            end = starts[i + 1] if i + 1 < len(groups) else None
            placed.append(
                {
                    "versions": [r.version for r in g],
                    "in_force": begin <= p_end and (end is None or end > p_start),
                    "ended_before": end is not None and end <= p_start,
                    "starts_after": begin > p_end,
                    "consistent": g[0].version in consistent,
                }
            )
        unit.in_force = [p["versions"] for p in placed if p["in_force"]]

    _verdict(unit, versions, sets, consistent, placed, dates)
    if unit.n_no_edition and unit.verdict != "NO_FIT":
        unit.reason += (
            f" {unit.n_no_edition} of {unit.n_records} letters fit no edition "
            f"and were left out."
        )


def _verdict(unit: Unit, versions: list[str], sets: list, consistent: frozenset,
             placed: list, dates: dict | None) -> None:
    n = len(sets)
    periods = unit.period
    if not sets:
        unit.verdict = "NO_FIT"
        unit.reason = (
            f"None of the {unit.n_records} letters fits any {unit.standard} edition."
        )
        return
    if not consistent:
        counts = {v: sum(1 for s in sets if v in s) for v in versions}
        top = max(counts.values())
        unit.best = [v for v in versions if counts[v] == top]
        unit.best_share = top / n
        unit.verdict = "MIXED"
        unit.reason = (
            f"The letters need different {unit.standard} editions: no single "
            f"edition fits all {n}; "
            f"{_names(unit.best)} fits {top} of {n}."
        )
        return
    if unit.n_discriminating == 0:
        unit.verdict = "UNDECIDED"
        unit.reason = f"None of the {n} letters tells the {unit.standard} editions apart."
        return
    if dates is None:
        unit.verdict = "NARROWED"
        unit.reason = (
            f"The letters fit {len(unit.consistent)} of {len(versions)} "
            f"{unit.standard} editions: {_names(unit.consistent)}."
        )
        return

    fitting = [p for p in placed if p["consistent"]]
    current = [v for p in fitting if p["in_force"] for v in p["versions"]]
    replaced = [v for p in fitting if p["ended_before"] for v in p["versions"]]
    if current and replaced:
        unit.verdict = "UNDECIDED"
        unit.reason = (
            f"The letters fit both editions in force in {periods} "
            f"({_names(current)}) and editions replaced before it began "
            f"({_names(replaced)})."
        )
    elif current:
        unit.verdict = "CURRENT"
        unit.reason = (
            f"The letters fit {_names(unit.consistent)}, in force during {periods}."
        )
    elif all(p["ended_before"] for p in fitting):
        unit.verdict = "BEHIND"
        unit.reason = (
            f"The letters fit only {_names(unit.consistent)}, replaced before "
            f"{periods} began."
        )
    elif all(p["starts_after"] for p in fitting):
        unit.verdict = "AHEAD"
        unit.reason = (
            f"The letters fit only {_names(unit.consistent)}, which took effect "
            f"after {periods} ended."
        )
    else:
        unit.verdict = "UNDECIDED"
        unit.reason = (
            f"The editions the letters fit ({_names(unit.consistent)}) cannot be "
            f"placed before, during or after {periods}."
        )


def build(records: list[Record], table: Table,
          period_start: int = DEFAULT_PERIOD_START,
          period_years: int = DEFAULT_PERIOD_YEARS,
          dates: dict | None = None) -> list[Unit] | None:
    """Timeline units, or None when no record has a readable test_year.

    Raises EditionDatesError when dates are given but an edition used by a
    unit has none.
    """
    if period_years < 1:
        raise ValueError("period_years must be at least 1")
    if not any(r.test_year is not None for r in records):
        return None
    units = _units(records, table, period_start, period_years)
    if dates is not None:
        _check_dates(units, dates)
    for unit in units:
        _judge(unit, table, dates)
    return units


def verdict_counts(units: list[Unit]) -> dict[str, int]:
    return {v: sum(1 for u in units if u.verdict == v) for v in VERDICTS}
