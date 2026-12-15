"""Glue between label-audit and the web page.

The page runs this module in the browser with Pyodide. It calls analyse()
once per file and explain() when someone clicks a flag. Nothing here changes
how the checks work: it runs the same package as the command line and only
reshapes the results for the page.
"""

import csv
import json
import math
import re
from collections import Counter, defaultdict
from dataclasses import replace
from pathlib import Path

from label_audit.breakpoints import interpret, load_breakpoints
from label_audit.checks import CHECK_CODES, run_all, swap
from label_audit.checks.common import (
    Table,
    checkable,
    effective_standard,
    letter_possible,
    row_categories,
    status,
    submitted_letter,
)
from label_audit.mic import MIC, bounds, snap
from label_audit.ncbi import import_ncbi
from label_audit.records import REQUIRED, load_records
from label_audit.report import write_outputs

# Flag rows sent to the page. All of them are still in flags.csv.
MAX_FLAG_ROWS = 3000
MAX_LABS = 40
MAX_DRUGS = 16
_VALID_FROM = re.compile(r"valid from (\d{4}-\d{2}-\d{2})")
LETTER_WORDS = {"S": "susceptible", "I": "intermediate", "R": "resistant",
                "NS": "non-susceptible"}

# State kept between analyse() and explain().
_state: dict = {}


def detect_format(path: str | Path) -> str:
    """'records' for label-audit's own CSV, else 'ncbi' for an NCBI export."""
    with Path(path).open(encoding="utf-8-sig", errors="replace") as handle:
        header = handle.readline()
    names = {n.strip().strip('"').lower() for n in re.split(r"[,\t]", header)}
    return "records" if all(c in names for c in REQUIRED) else "ncbi"


def valid_from(source: str) -> str | None:
    match = _VALID_FROM.search(source)
    return match.group(1) if match else None


def _finite(value: float | None) -> float | None:
    return value if value is not None and math.isfinite(value) else None


def _mic_bounds(rec) -> tuple[float | None, float | None]:
    """Lowest and highest dilution step the MIC allows (None if open-ended)."""
    if rec.mic is None:
        return None, None
    low, high = bounds(replace(rec.mic, value=snap(rec.mic.value)))
    return _finite(low), _finite(high)


def _editions(table: Table, rec) -> list:
    return table.editions(effective_standard(rec, table), rec.drug, rec.organism)


def _labs(records, flags) -> list[dict]:
    per_lab = Counter(r.bioproject for r in records)
    flagged = defaultdict(set)
    checks = defaultdict(Counter)
    for f in flags:
        flagged[f.bioproject].add(f.record_id)
        checks[f.bioproject][f.check] += 1
    labs = [
        {
            "bioproject": lab,
            "n_records": n,
            "n_flagged": len(flagged[lab]),
            "share_flagged": len(flagged[lab]) / n if n else 0.0,
            "checks": dict(checks[lab]),
        }
        for lab, n in per_lab.items()
    ]
    labs.sort(key=lambda d: (-d["n_flagged"], -d["share_flagged"], d["bioproject"]))
    return labs[:MAX_LABS]


def _swaps(summaries) -> list[dict]:
    out = []
    for g in summaries:
        if g.result != "flagged":
            continue
        cells = {s: {i: 0 for i in "SIR"} for s in "SIR"}
        for (submitted, implied), n in g.cells.items():
            if submitted in cells and implied in cells[submitted]:
                cells[submitted][implied] += n
        out.append({
            "bioproject": g.bioproject,
            "drug": g.drug,
            "n_decidable": g.n_decidable,
            "agreement": g.agreement,
            "swapped_agreement": g.swapped_agreement,
            "cells": cells,
        })
    return out


def _time_machine(records, table: Table) -> list[dict]:
    """S/I/R counts for each drug's MICs under every edition in the table.

    Each distinct MIC is interpreted once per edition, so this stays fast on
    large files.
    """
    pairs: dict[tuple, Counter] = defaultdict(Counter)
    for rec in records:
        if checkable(rec, table):
            pairs[(rec.organism, rec.drug)][(rec.mic.sign, rec.mic.value, rec.mic.raw)] += 1
    out = []
    ranked = sorted(pairs.items(), key=lambda kv: -sum(kv[1].values()))
    for (organism, drug), mics in ranked[:MAX_DRUGS]:
        rows = table.editions("EUCAST", drug, organism)
        if len(rows) < 2:
            continue
        by_edition = []
        for row in rows:
            tally = Counter()
            for (sign, value, raw), n in mics.items():
                cat = interpret(MIC(value=value, sign=sign, raw=raw), row).category
                tally[cat or "uncertain"] += n
            by_edition.append({
                "version": row.version,
                "valid_from": valid_from(row.source),
                "s_le": row.s_le,
                "r_gt": row.r_gt,
                "S": tally["S"], "I": tally["I"], "R": tally["R"],
                "uncertain": tally["uncertain"],
            })
        first, last = by_edition[0], by_edition[-1]
        moved = sum(abs(first[k] - last[k]) for k in "SIR") // 2
        out.append({
            "organism": organism,
            "drug": drug,
            "n": sum(mics.values()),
            "by_edition": by_edition,
            "moved": moved,
        })
    return out


def _write_labels(path: Path, records, flags, table: Table) -> None:
    """Each record with the letter its MIC implies and its flag codes."""
    codes = defaultdict(list)
    for f in flags:
        if f.check not in codes[f.record_id]:
            codes[f.record_id].append(f.check)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["record_id", "biosample", "bioproject", "organism", "drug",
                         "submitted_letter", "mic", "standard_recorded",
                         "edition_used", "implied_letter", "status", "flags"])
        for rec in records:
            edition, implied = "", ""
            if checkable(rec, table):
                row, letter = swap.implied_for(rec, table)
                if row is not None:
                    edition = f"{row.standard} {row.version}"
                    implied = letter or "uncertain"
            writer.writerow([rec.record_id, rec.biosample, rec.bioproject,
                             rec.organism, rec.drug, rec.letter_raw, rec.mic_raw,
                             rec.standard, edition, implied, status(rec, table),
                             ";".join(codes[rec.record_id])])


def analyse(input_path: str, breakpoints_path: str, out_dir: str,
            blank_standard: str = "eucast") -> str:
    """Run every check on one uploaded file. Returns JSON for the page."""
    input_path, out = Path(input_path), Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    fmt = detect_format(input_path)
    import_summary = None
    records_path = input_path
    if fmt == "ncbi":
        records_path = out / "records.csv"
        import_summary = import_ncbi(input_path, records_path)

    table = Table(load_breakpoints(breakpoints_path), blank_standard, "as-i")
    records = load_records(records_path)
    result = run_all(records, table)
    write_outputs(out, result, records_path, Path(breakpoints_path), table)
    _write_labels(out / "labels_checked.csv", records, result.flags, table)

    by_id = {r.record_id: r for r in records}
    check_rows = Counter(f.check for f in result.flags)
    check_records = {c: len({f.record_id for f in result.flags if f.check == c})
                     for c in CHECK_CODES}
    flags = []
    for f in result.flags[:MAX_FLAG_ROWS]:
        rec = by_id.get(f.record_id)
        flags.append({
            "record_id": f.record_id,
            "biosample": rec.biosample if rec else "",
            "organism": rec.organism if rec else "",
            "bioproject": f.bioproject,
            "drug": f.drug,
            "check": f.check,
            "level": f.level,
            "submitted": f.submitted_letter,
            "mic": f.mic,
            "implied": f.implied_letter,
            "reason": f.reason,
        })

    _state.clear()
    _state.update(records=by_id, table=table)

    data = {
        "input_format": fmt,
        "import_summary": import_summary,
        "n_records": result.n_records,
        "n_flag_rows": len(result.flags),
        "n_records_flagged": result.n_records_flagged,
        "n_checkable": result.status_counts.get("checkable", 0),
        "status_counts": dict(result.status_counts),
        "checks": [{"code": c, "rows": check_rows.get(c, 0),
                    "records": check_records[c]} for c in CHECK_CODES],
        "labs": _labs(records, result.flags),
        "n_labs": len({r.bioproject for r in records}),
        "n_labs_flagged": len({f.bioproject for f in result.flags}),
        "flags": flags,
        "flags_truncated": len(result.flags) > MAX_FLAG_ROWS,
        "swaps": _swaps(result.summaries),
        "time_machine": _time_machine(records, table),
        "downloads": sorted(p.name for p in out.iterdir() if p.is_file()),
    }
    return json.dumps(data, default=str, allow_nan=False)


def explain(record_id: str) -> str:
    """Every edition's cutoffs for one record, and which letters each allows."""
    rec = _state["records"][record_id]
    table: Table = _state["table"]
    letter = submitted_letter(rec, table)
    editions = []
    for row in _editions(table, rec):
        if rec.mic is None:
            break
        possible = row_categories(interpret(rec.mic, row).possible, row, table)
        editions.append({
            "version": row.version,
            "valid_from": valid_from(row.source),
            "s_le": row.s_le,
            "r_gt": row.r_gt,
            "possible": sorted(possible, key="SIR".index),
            "fits": bool(letter) and letter_possible(letter, possible),
            "named": rec.standard_version == row.version,
        })
    mic_low, mic_high = _mic_bounds(rec)
    return json.dumps({
        "record_id": rec.record_id,
        "biosample": rec.biosample,
        "bioproject": rec.bioproject,
        "organism": rec.organism,
        "drug": rec.drug,
        "submitted": rec.letter_raw,
        "letter": letter,
        "letter_word": LETTER_WORDS.get(letter or "", rec.letter_raw),
        "mic": rec.mic_raw,
        "mic_low": mic_low,
        "mic_high": mic_high,
        "standard": effective_standard(rec, table),
        "standard_version": rec.standard_version,
        "editions": editions,
    }, allow_nan=False)
