"""Load breakpoint tables and interpret MICs against them."""

import csv
import math
from dataclasses import dataclass, replace
from pathlib import Path

from label_audit.mic import MIC, bounds, snap

COLUMNS = (
    "standard",
    "version",
    "organism_group",
    "drug",
    "s_le",
    "r_gt",
    "r_ge",
    "source",
)
STANDARDS = ("EUCAST", "CLSI")
# Optional. Says whether the category between S and R is I or SDD. A missing
# column or a blank cell means I.
OPTIONAL_COLUMNS = ("middle_category",)
MIDDLE_CATEGORIES = ("I", "SDD")


class BreakpointFileError(ValueError):
    """Raised when a breakpoint file is missing or malformed."""


@dataclass(frozen=True)
class BreakpointRow:
    standard: str
    version: str
    organism_group: str
    drug: str
    s_le: float
    r_gt: float | None
    r_ge: float | None
    source: str
    middle_category: str = "I"


@dataclass(frozen=True)
class Interpretation:
    """The result of interpreting one MIC.

    category is the single S, I or R the MIC implies, or None when a censored
    MIC could fall in more than one category. possible holds every category
    the MIC could fall in; when category is set it is just that category.
    """

    category: str | None
    reason: str | None = None
    possible: frozenset = frozenset()

    def __post_init__(self):
        if self.category is not None and not self.possible:
            object.__setattr__(self, "possible", frozenset({self.category}))


def _number(text: str, column: str, where: str) -> float | None:
    text = text.strip()
    if text == "":
        return None
    try:
        value = float(text)
    except ValueError:
        raise BreakpointFileError(
            f"{where}: {column} is not a number: {text!r}"
        ) from None
    if not math.isfinite(value) or value <= 0:
        raise BreakpointFileError(f"{where}: {column} must be positive: {text!r}")
    return value


def _row(record: dict, where: str) -> BreakpointRow:
    if None in record:
        raise BreakpointFileError(f"{where}: too many fields")
    if any(v is None for v in record.values()):
        raise BreakpointFileError(f"{where}: too few fields")
    text = {k: record[k].strip() for k in COLUMNS}

    standard = text["standard"]
    if standard not in STANDARDS:
        raise BreakpointFileError(
            f"{where}: standard must be EUCAST or CLSI, got {standard!r}"
        )
    for column in ("version", "organism_group", "drug"):
        if text[column] == "":
            raise BreakpointFileError(f"{where}: {column} is empty")

    s_le = _number(text["s_le"], "s_le", where)
    r_gt = _number(text["r_gt"], "r_gt", where)
    r_ge = _number(text["r_ge"], "r_ge", where)
    if s_le is None:
        raise BreakpointFileError(f"{where}: s_le is empty")

    if standard == "EUCAST":
        if r_gt is None or r_ge is not None:
            raise BreakpointFileError(
                f"{where}: EUCAST rows must fill r_gt and leave r_ge empty"
            )
        if s_le > r_gt:
            raise BreakpointFileError(f"{where}: s_le ({s_le:g}) > r_gt ({r_gt:g})")
    else:
        if r_ge is None or r_gt is not None:
            raise BreakpointFileError(
                f"{where}: CLSI rows must fill r_ge and leave r_gt empty"
            )
        if s_le >= r_ge:
            raise BreakpointFileError(f"{where}: s_le ({s_le:g}) >= r_ge ({r_ge:g})")

    middle = (record.get("middle_category") or "").strip().upper() or "I"
    if middle not in MIDDLE_CATEGORIES:
        raise BreakpointFileError(
            f"{where}: middle_category must be I, SDD or empty, "
            f"got {record['middle_category'].strip()!r}"
        )

    r_name, r = ("r_gt", r_gt) if standard == "EUCAST" else ("r_ge", r_ge)
    if s_le != r and snap(s_le) == snap(r):
        raise BreakpointFileError(
            f"{where}: s_le ({s_le:g}) and {r_name} ({r:g}) "
            "are the same dilution step"
        )

    return BreakpointRow(
        standard=standard,
        version=text["version"],
        organism_group=text["organism_group"],
        drug=text["drug"],
        s_le=s_le,
        r_gt=r_gt,
        r_ge=r_ge,
        source=text["source"],
        middle_category=middle,
    )


def load_breakpoints(path: str | Path) -> list[BreakpointRow]:
    """Load and validate a breakpoint CSV."""
    path = Path(path)
    try:
        handle = path.open(newline="", encoding="utf-8")
    except OSError as exc:
        raise BreakpointFileError(f"{path}: cannot open: {exc.strerror}") from None

    with handle:
        reader = csv.DictReader(handle)
        header = reader.fieldnames
        if header is None:
            raise BreakpointFileError(f"{path}: file is empty")
        missing = [c for c in COLUMNS if c not in header]
        if missing:
            raise BreakpointFileError(
                f"{path}: missing columns: {', '.join(missing)}"
            )

        rows = []
        seen = {}
        for record in reader:
            where = f"{path}:{reader.line_num}"
            row = _row(record, where)
            key = (row.standard, row.version, row.organism_group, row.drug)
            if key in seen:
                raise BreakpointFileError(
                    f"{where}: duplicate of line {seen[key]} "
                    f"({row.standard} {row.version}, {row.organism_group}, {row.drug})"
                )
            seen[key] = reader.line_num
            rows.append(row)

    if not rows:
        raise BreakpointFileError(f"{path}: no breakpoint rows")
    return rows


def _classify(value: float, s_le: float, r: float, standard: str) -> str:
    if value <= s_le:
        return "S"
    if standard == "EUCAST":
        return "R" if value > r else "I"
    return "R" if value >= r else "I"


def _describe(row: BreakpointRow) -> str:
    if row.standard == "EUCAST":
        limits = f"s_le={row.s_le:g}, r_gt={row.r_gt:g}"
    else:
        limits = f"s_le={row.s_le:g}, r_ge={row.r_ge:g}"
    return f"{row.standard} {row.version} ({limits})"


def interpret(mic: MIC, row: BreakpointRow) -> Interpretation:
    """Interpret an MIC as S, I or R.

    Returns category None with a reason when a censored MIC could fall in more
    than one category. possible always lists the categories the MIC could
    fall in, so a letter outside it is wrong even when category is None.

    The MIC and both breakpoints are snapped to the doubling-dilution grid
    with snap() before comparing, so 0.0625 and 0.06 are the same step. This
    only affects the comparison; mic.value and mic.raw are left as parsed.
    One consequence is that gradient-strip readings between steps round up to
    the next step (1.5 is read as 2, 3 as 4).
    """
    s_le = snap(row.s_le)
    r = snap(row.r_gt if row.standard == "EUCAST" else row.r_ge)
    low, high = bounds(replace(mic, value=snap(mic.value)))
    low_cat = _classify(low, s_le, r, row.standard)
    high_cat = _classify(high, s_le, r, row.standard)
    if low_cat == high_cat:
        return Interpretation(low_cat)
    possible = "SIR"["SIR".index(low_cat) : "SIR".index(high_cat) + 1]
    if row.standard == "EUCAST" and s_le == r:
        possible = possible.replace("I", "")
    return Interpretation(
        None,
        f"MIC {mic.raw!r} could be {' or '.join(possible)} under {_describe(row)}",
        frozenset(possible),
    )
