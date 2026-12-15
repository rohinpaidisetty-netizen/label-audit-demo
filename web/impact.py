"""What label problems change downstream: the antibiogram, a breakpoint
change, and the labels a model would train on.

All three use only results that the EUCAST rules can read: an organism and
drug with EUCAST breakpoints and an MIC. Nothing here changes a check.
"""

import csv
import math
import re
from collections import Counter, defaultdict
from dataclasses import replace
from pathlib import Path

from label_audit.breakpoints import interpret
from label_audit.checks.common import Table, checkable, effective_standard
from label_audit.mic import bounds, snap

MIN_ISOLATES = 30   # CLSI M39 reports percent susceptible only from 30+ isolates
MAX_PAIRS = 24
OPEN = 99           # stands in for an open end of an MIC range, in log2 steps


def wilson(k: int, n: int, z: float = 1.96) -> list[float | None]:
    if n == 0:
        return [None, None]
    p = k / n
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return [max(0.0, mid - half), min(1.0, mid + half)]


def _share_s(letters: list[str]) -> dict:
    n = len(letters)
    k = sum(1 for x in letters if x == "S")
    return {"n": n, "s": k, "pct": k / n if n else None, "ci": wilson(k, n)}


def _first_per_isolate(records) -> list:
    """One result per isolate and drug, the first in the file (as in M39)."""
    seen, out = set(), []
    for rec in records:
        key = (rec.biosample, rec.drug.casefold())
        if key not in seen:
            seen.add(key)
            out.append(rec)
    return out


def antibiogram(records, table: Table, flagged_ids: set) -> list[dict]:
    """Percent S per organism and drug, three ways, on the same isolates.

    submitted: the labs' own letters.
    rederived: each MIC read under the newest EUCAST edition.
    flags_dropped: the labs' letters with flagged results left out.
    """
    groups = defaultdict(list)
    for rec in _first_per_isolate(records):
        if checkable(rec, table) and rec.letter in ("S", "I", "R", "NS"):
            groups[(effective_standard(rec, table), rec.organism, rec.drug)].append(rec)
    rows = []
    for (standard, organism, drug), recs in groups.items():
        newest = table.editions(standard, drug, organism)
        if not newest or len(recs) < MIN_ISOLATES:
            continue
        newest = newest[-1]
        both = [(r, interpret(r.mic, newest).category) for r in recs]
        both = [(r, c) for r, c in both if c]          # MICs the edition can read
        if len(both) < MIN_ISOLATES:
            continue
        submitted = _share_s([r.letter for r, _ in both])
        rederived = _share_s([c for _, c in both])
        kept = [r.letter for r, _ in both if r.record_id not in flagged_ids]
        dropped = _share_s(kept)
        rows.append({
            "organism": organism, "drug": drug, "standard": standard, "edition": newest.version,
            "submitted": submitted, "rederived": rederived, "flags_dropped": dropped,
            "changed": sum(1 for r, c in both if (r.letter == "S") != (c == "S")),
            "delta": None if submitted["pct"] is None else rederived["pct"] - submitted["pct"],
        })
    rows.sort(key=lambda r: (-abs(r["delta"] or 0), -r["submitted"]["n"]))
    return rows[:MAX_PAIRS]


def _steps(rec) -> tuple[int, int]:
    """The MIC's lowest and highest possible dilution step (log2 mg/L)."""
    low, high = bounds(replace(rec.mic, value=snap(rec.mic.value)))
    lo = round(math.log2(low)) if low > 0 else -OPEN
    hi = round(math.log2(high)) if math.isfinite(high) else OPEN
    return lo, hi


def simulator(records, table: Table) -> list[dict]:
    """MIC tallies per organism and drug, for trying any cutoffs in the page."""
    groups = defaultdict(Counter)
    letters = defaultdict(Counter)
    for rec in _first_per_isolate(records):
        if checkable(rec, table) and effective_standard(rec, table) == "EUCAST":
            groups[(rec.organism, rec.drug)][_steps(rec)] += 1
            letters[(rec.organism, rec.drug)][rec.letter or "?"] += 1
    out = []
    for (organism, drug), mics in sorted(groups.items(), key=lambda kv: -sum(kv[1].values())):
        eds = table.editions("EUCAST", drug, organism)
        if not eds or sum(mics.values()) < 10:
            continue
        out.append({
            "organism": organism, "drug": drug, "n": sum(mics.values()),
            "mics": [{"lo": lo, "hi": hi, "n": n} for (lo, hi), n in sorted(mics.items())],
            "editions": [{"version": e.version, "s_le": e.s_le, "r_gt": e.r_gt,
                          "valid_from": _valid_from(e.source)} for e in eds],
            "submitted": dict(letters[(organism, drug)]),
        })
        if len(out) >= MAX_PAIRS:
            break
    return out


def _valid_from(source: str) -> str | None:
    m = re.search(r"valid from (\d{4}-\d{2}-\d{2})", source)
    return m.group(1) if m else None


def eucast_versions(table: Table) -> list[dict]:
    seen = {}
    for r in table.rows:
        if r.standard == "EUCAST" and r.version not in seen:
            seen[r.version] = _valid_from(r.source)
    order = sorted(seen, key=lambda v: tuple(int(p) for p in v.split(".")))
    return [{"version": v, "valid_from": seen[v]} for v in order]


def harmonize(records, table: Table, version: str, path: Path,
              other_standards: bool, flags: dict) -> dict:
    """Relabel every readable result under one EUCAST edition and write a CSV.

    Results whose organism and drug have no row in that edition, or whose MIC
    the edition can't read to one letter (for example "<=4" across a
    cutoff), keep a blank harmonized letter and say why.
    """
    counts = Counter()
    with path.open("w", newline="", encoding="utf-8") as handle:
        w = csv.writer(handle, lineterminator="\n")
        w.writerow(["record_id", "biosample", "bioproject", "organism", "drug", "mic",
                    "submitted_standard", "submitted_letter", "harmonized_letter",
                    "edition", "changed", "note", "flags"])
        for rec in records:
            row = table.edition("EUCAST", version, rec.drug, rec.organism)
            letter, note = "", ""
            if rec.mic is None:
                note = "no MIC"
            elif row is None:
                note = f"no EUCAST {version} breakpoint for this organism and drug"
            elif rec.standard != "EUCAST" and not other_standards:
                note = f"tested under {rec.standard or 'no recorded standard'}; not relabeled"
            else:
                letter = interpret(rec.mic, row).category or ""
                if not letter:
                    note = "MIC can't be read to one letter in this edition"
            changed = bool(letter) and rec.letter in ("S", "I", "R") and letter != rec.letter
            counts["relabeled" if letter else "left blank"] += 1
            counts["changed"] += changed
            w.writerow([rec.record_id, rec.biosample, rec.bioproject, rec.organism,
                        rec.drug, rec.mic_raw, rec.standard, rec.letter_raw, letter,
                        f"EUCAST {version}" if letter else "", "yes" if changed else "",
                        note, ";".join(flags.get(rec.record_id, []))])
    return dict(counts)
