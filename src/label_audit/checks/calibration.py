"""C7 MIC calibration: a unit's wild-type MIC mode against a reference mode.

A unit is a submitter group (bioproject), species (the record's organism)
and drug. C7 uses MIC values and signs only. It never reads S/I/R letters,
breakpoints or genome data.
"""

import csv
import math
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from label_audit.records import Record

# Fixed on 2026-11-28 before any real-data run. These must not be tuned on
# real data.
GRID_TOLERANCE = 0.05
WINDOW_LOW_DIVISOR = 8
WINDOW_HIGH_ECOFF_FACTOR = 4
PEAK_MIN_SHARE = 0.20
TRUNCATED_SHARE = 0.50
MODE_SHIFT_LOG2 = 2
DEFAULT_MIN_N = 50

THRESHOLDS = {
    "grid_tolerance": GRID_TOLERANCE,
    "window_low": f"ref_mode / {WINDOW_LOW_DIVISOR}",
    "window_high": f"{WINDOW_HIGH_ECOFF_FACTOR} * ecoff",
    "peak_min_share": PEAK_MIN_SHARE,
    "truncated_share": TRUNCATED_SHARE,
    "mode_shift_log2": MODE_SHIFT_LOG2,
}

NO_REFERENCE = "C7_NO_REFERENCE"
TRUNCATED_RANGE = "C7_TRUNCATED_RANGE"
INSUFFICIENT = "C7_INSUFFICIENT"
MODE_SHIFT = "C7_MODE_SHIFT"
OK = "C7_OK"
FLAGS = (NO_REFERENCE, TRUNCATED_RANGE, INSUFFICIENT, MODE_SHIFT, OK)

REFERENCE_COLUMNS = (
    "species", "drug", "ref_mode_mg_l", "ecoff_mg_l", "source", "accessed",
)
UNIT_COLUMNS = (
    "group",
    "species",
    "drug",
    "n_mic",
    "n_window",
    "n_offgrid",
    "unit_mode",
    "ref_mode",
    "ecoff",
    "shift_log2",
    "global_mode_shift_log2",
    "share_left_censored_above_mode",
    "flag",
    "reason",
)

LEFT_CENSORED = ("<", "<=")
RIGHT_CENSORED = (">", ">=")

# Conventional labels for doubling-dilution steps below 0.125 mg/L.
_LABELS = {
    -4: "0.06",
    -5: "0.03",
    -6: "0.016",
    -7: "0.008",
    -8: "0.004",
    -9: "0.002",
    -10: "0.001",
}


class MICReferenceError(ValueError):
    """Raised when a MIC reference file is missing or malformed."""


def on_grid(value: float) -> float | None:
    """The doubling-dilution step 2**k within 5 percent of value, or None."""
    if not value > 0 or not math.isfinite(value):
        return None
    step = 2.0 ** round(math.log2(value))
    # The small slack keeps a reading exactly 5 percent off on the grid.
    return step if abs(value / step - 1) <= GRID_TOLERANCE + 1e-9 else None


def label(value: float | None) -> str:
    """A grid value as usually written, so 0.0625 reads 0.06."""
    if value is None:
        return ""
    k = round(math.log2(value))
    if k in _LABELS and value == 2.0 ** k:
        return _LABELS[k]
    return f"{value:g}"


@dataclass(frozen=True)
class Reference:
    species: str
    drug: str
    ref_mode: float
    ecoff: float
    source: str
    accessed: str


def _key(species: str, drug: str) -> tuple[str, str]:
    return species.strip().casefold(), drug.strip().casefold()


def _grid_value(text: str, column: str, where: str) -> float:
    try:
        value = float(text)
    except ValueError:
        raise MICReferenceError(f"{where}: {column} {text!r} is not a number") from None
    if not (math.isfinite(value) and value > 0):
        raise MICReferenceError(f"{where}: {column} {text!r} must be positive")
    step = on_grid(value)
    if step is None:
        raise MICReferenceError(
            f"{where}: {column} {text!r} is not a doubling-dilution step"
        )
    return step


def load_mic_reference(path: str | Path) -> dict[tuple[str, str], Reference]:
    """Load a MIC reference CSV keyed by (species, drug), ignoring case."""
    path = Path(path)
    try:
        handle = path.open(newline="", encoding="utf-8")
    except OSError as exc:
        raise MICReferenceError(f"{path}: cannot open: {exc.strerror}") from None

    with handle:
        reader = csv.DictReader(handle)
        header = reader.fieldnames
        if header is None:
            raise MICReferenceError(f"{path}: file is empty")
        missing = [c for c in REFERENCE_COLUMNS if c not in header]
        if missing:
            raise MICReferenceError(f"{path}: missing columns: {', '.join(missing)}")
        table: dict[tuple[str, str], Reference] = {}
        seen: dict[tuple[str, str], int] = {}
        for row in reader:
            where = f"{path}:{reader.line_num}"
            if None in row:
                raise MICReferenceError(f"{where}: too many fields")
            if any(v is None for v in row.values()):
                raise MICReferenceError(f"{where}: too few fields")
            species = row["species"].strip()
            drug = row["drug"].strip()
            if species == "" or drug == "":
                raise MICReferenceError(f"{where}: species and drug must not be empty")
            ref_mode = _grid_value(row["ref_mode_mg_l"].strip(), "ref_mode_mg_l", where)
            ecoff = _grid_value(row["ecoff_mg_l"].strip(), "ecoff_mg_l", where)
            if ecoff < ref_mode:
                raise MICReferenceError(f"{where}: ecoff_mg_l is below ref_mode_mg_l")
            key = _key(species, drug)
            if key in seen:
                raise MICReferenceError(
                    f"{where}: {species} / {drug} already given on line {seen[key]}"
                )
            seen[key] = reader.line_num
            table[key] = Reference(
                species, drug, ref_mode, ecoff,
                row["source"].strip(), row["accessed"].strip(),
            )
    return table


def reference_sources(reference: dict[tuple[str, str], Reference]) -> list[dict]:
    """Distinct source and accessed pairs, in file order."""
    pairs = dict.fromkeys((r.source, r.accessed) for r in reference.values())
    return [{"source": s, "accessed": a} for s, a in pairs]


@dataclass
class UnitSummary:
    group: str
    species: str
    drug: str
    n_mic: int = 0
    n_window: int = 0
    n_offgrid: int = 0
    unit_mode: float | None = None
    ref_mode: float | None = None
    ecoff: float | None = None
    shift_log2: int | None = None
    global_mode_shift_log2: int | None = None
    share_left_censored_above_mode: float | None = None
    flag: str = NO_REFERENCE
    reason: str = ""

    def as_row(self) -> tuple:
        def num(v):
            return "" if v is None else str(v)

        share = self.share_left_censored_above_mode
        return (
            self.group,
            self.species,
            self.drug,
            self.n_mic,
            self.n_window,
            self.n_offgrid,
            label(self.unit_mode),
            label(self.ref_mode),
            label(self.ecoff),
            num(self.shift_log2),
            num(self.global_mode_shift_log2),
            "" if share is None else f"{share:.4f}",
            self.flag,
            self.reason,
        )


def global_mode(counts: Counter) -> float | None:
    """The most frequent value, ties to the lower value."""
    if not counts:
        return None
    return min(counts, key=lambda v: (-counts[v], v))


def wild_type_mode(counts: Counter) -> float | None:
    """The lowest local maximum holding at least PEAK_MIN_SHARE of the counts.

    A value v is a local maximum when its count is at least the count at v/2
    and at 2v. Falls back to the global mode when no peak qualifies.
    """
    total = sum(counts.values())
    for v in sorted(counts):
        c = counts[v]
        if (
            c >= counts.get(v / 2, 0)
            and c >= counts.get(v * 2, 0)
            and c >= PEAK_MIN_SHARE * total
        ):
            return v
    return global_mode(counts)


def _shift(mode: float | None, ref_mode: float) -> int | None:
    return None if mode is None else round(math.log2(mode / ref_mode))


def _dilutions(shift: int) -> str:
    word = "dilution" if abs(shift) == 1 else "dilutions"
    return f"{shift:+d} {word}" if shift else f"0 {word}"


def _assess(unit: UnitSummary, mics: list, ref: Reference | None, min_n: int) -> None:
    unit.n_mic = len(mics)
    grid = [(m, on_grid(m.value)) for m in mics]
    unit.n_offgrid = sum(1 for _, g in grid if g is None)
    if ref is None:
        unit.flag = NO_REFERENCE
        unit.reason = (
            f"no reference row for {unit.species} / {unit.drug}, n_mic = {unit.n_mic}"
        )
        return

    unit.ref_mode, unit.ecoff = ref.ref_mode, ref.ecoff
    low = ref.ref_mode / WINDOW_LOW_DIVISOR
    high = ref.ecoff * WINDOW_HIGH_ECOFF_FACTOR
    counts = Counter(
        g for m, g in grid
        if m.sign == "=" and g is not None and low <= g <= high
    )
    unit.n_window = sum(counts.values())
    unit.unit_mode = wild_type_mode(counts)
    unit.shift_log2 = _shift(unit.unit_mode, ref.ref_mode)
    unit.global_mode_shift_log2 = _shift(global_mode(counts), ref.ref_mode)
    above = sum(
        1 for m, g in grid
        if m.sign in LEFT_CENSORED and (g if g is not None else m.value) > ref.ref_mode
    )
    share = above / unit.n_mic if unit.n_mic else 0.0
    unit.share_left_censored_above_mode = share

    ref_text = f"reference {label(ref.ref_mode)} mg/L"
    if share >= TRUNCATED_SHARE:
        unit.flag = TRUNCATED_RANGE
        unit.reason = (
            f"{share:.0%} of MICs reported as <c or <=c with c above {ref_text}, "
            f"n_mic = {unit.n_mic}"
        )
        return
    if unit.n_window < min_n:
        unit.flag = INSUFFICIENT
        unit.reason = (
            f"{unit.n_window} MICs in the wild-type window, below the minimum "
            f"{min_n}"
        )
        return
    summary = (
        f"wild-type mode {label(unit.unit_mode)} mg/L vs {ref_text} "
        f"({_dilutions(unit.shift_log2)}), n = {unit.n_window}"
    )
    if abs(unit.shift_log2) >= MODE_SHIFT_LOG2:
        unit.flag = MODE_SHIFT
        direction = "up" if unit.shift_log2 > 0 else "down"
        unit.reason = f"mode shifted {direction}: {summary}"
    else:
        unit.flag = OK
        unit.reason = summary


def summarise(records: list[Record],
              reference: dict[tuple[str, str], Reference],
              min_n: int = DEFAULT_MIN_N) -> list[UnitSummary]:
    """One summary per bioproject, species and drug with at least one MIC."""
    units: dict[tuple, UnitSummary] = {}
    mics: dict[tuple, list] = {}
    for rec in records:
        if rec.mic is None:
            continue
        key = (rec.bioproject, rec.organism.casefold(), rec.drug.casefold())
        if key not in units:
            units[key] = UnitSummary(rec.bioproject, rec.organism, rec.drug)
            mics[key] = []
        mics[key].append(rec.mic)
    for key, unit in units.items():
        _assess(unit, mics[key], reference.get(_key(unit.species, unit.drug)), min_n)
    return [units[k] for k in sorted(units)]


def flag_counts(units: list[UnitSummary]) -> dict[str, int]:
    counts = Counter(u.flag for u in units)
    return {f: counts.get(f, 0) for f in FLAGS}
