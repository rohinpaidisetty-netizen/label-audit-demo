"""Write the run outputs: flags, bioproject summary, HTML report, run record."""

import csv
import hashlib
import html
import json
import re
import subprocess
import tomllib
from datetime import datetime, timezone
from pathlib import Path

from label_audit import __version__, timeline
from label_audit.checks import CHECK_CODES, RunResult, calibration
from label_audit.checks.common import FLAG_COLUMNS, Table
from label_audit.checks.swap import THRESHOLDS

SUMMARY_COLUMNS = (
    "bioproject",
    "drug",
    "n",
    "n_decidable",
    "agreement",
    "swapped_agreement",
    "c4_result",
)
SUBMITTED = ("S", "I", "R", "NS")
RECORDED_STANDARDS = ("EUCAST", "CLSI", "blank", "other")
IMPLIED = ("S", "I", "R")


def sha256(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 16), b""):
            digest.update(block)
    return digest.hexdigest()


PACKAGE_NAME = "label-audit"
COMMIT_FILE = "_commit.txt"
_SHA_RE = re.compile(r"^[0-9a-f]{40}$")


def _git(args: list[str], cwd: Path) -> str | None:
    try:
        out = subprocess.run(
            ["git", *args], cwd=cwd, capture_output=True, text=True, timeout=10
        )
    except (OSError, subprocess.SubprocessError):
        return None
    text = out.stdout.strip()
    return text if out.returncode == 0 and text else None


def _is_label_audit_project(top: Path) -> bool:
    try:
        with (top / "pyproject.toml").open("rb") as handle:
            project = tomllib.load(handle).get("project", {})
    except (OSError, tomllib.TOMLDecodeError):
        return False
    return isinstance(project, dict) and project.get("name") == PACKAGE_NAME


def git_commit(package_dir: Path | None = None) -> str | None:
    """The commit this copy of the package was built from, or None.

    Inside a label-audit git checkout, HEAD. Otherwise the SHA that git
    archive wrote into _commit.txt, if any. The HEAD of some other
    repository that happens to contain the package is never used.
    """
    package_dir = Path(package_dir or Path(__file__).resolve().parent)
    top = _git(["rev-parse", "--show-toplevel"], package_dir)
    if top is not None and _is_label_audit_project(Path(top)):
        head = _git(["rev-parse", "HEAD"], package_dir)
        if head is not None:
            return head
    try:
        stamped = (package_dir / COMMIT_FILE).read_text(encoding="utf-8").strip()
    except OSError:
        return None
    return stamped if _SHA_RE.match(stamped) else None


def _ratio(value: float | None) -> str:
    return "" if value is None else f"{value:.4f}"


def write_flags(path: Path, result: RunResult) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(FLAG_COLUMNS)
        for f in result.flags:
            writer.writerow(f.as_row())


def write_summary(path: Path, result: RunResult) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(SUMMARY_COLUMNS)
        for g in result.summaries:
            writer.writerow(
                (
                    g.bioproject,
                    g.drug,
                    g.n,
                    g.n_decidable,
                    _ratio(g.agreement),
                    _ratio(g.swapped_agreement),
                    g.result,
                )
            )


def write_c7_units(path: Path, units: list) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(calibration.UNIT_COLUMNS)
        for unit in units:
            writer.writerow(unit.as_row())


def write_timeline(path: Path, units: list) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(timeline.COLUMNS)
        for unit in units:
            writer.writerow(unit.as_row())


def _table(head: list[str], rows: list[list]) -> str:
    e = html.escape
    out = ["<table>", "<tr>" + "".join(f"<th>{e(str(h))}</th>" for h in head) + "</tr>"]
    for row in rows:
        out.append("<tr>" + "".join(f"<td>{e(str(c))}</td>" for c in row) + "</tr>")
    out.append("</table>")
    return "\n".join(out)


def recorded_bucket(standard: str) -> str:
    """EUCAST, CLSI, blank or other, for the standard named on a record."""
    if standard == "":
        return "blank"
    return standard if standard in ("EUCAST", "CLSI") else "other"


def render_html(result: RunResult, sdd_mapping: str = "as-i") -> str:
    e = html.escape
    totals = {code: {b: 0 for b in RECORDED_STANDARDS} for code in CHECK_CODES}
    for f in result.flags:
        totals[f.check][recorded_bucket(f.standard_recorded)] += 1
    per_check = [
        [code, sum(n.values())] + [n[b] for b in RECORDED_STANDARDS]
        for code, n in totals.items()
    ]
    parts = [
        "<!doctype html>",
        '<html lang="en"><head><meta charset="utf-8">',
        "<title>label-audit report</title>",
        "<style>body{font-family:sans-serif;margin:2em}"
        "table{border-collapse:collapse;margin:0.5em 0 1.5em}"
        "td,th{border:1px solid #999;padding:0.2em 0.6em;text-align:right}"
        "th:first-child,td:first-child{text-align:left}</style>",
        "</head><body>",
        "<h1>label-audit report</h1>",
        f"<p>{result.n_records} records read. {len(result.flags)} flag rows. "
        f"{result.n_records_flagged} records with at least one flag.</p>",
        f"<p>SDD mapping: {e(sdd_mapping)}.</p>",
        "<h2>Flags per check</h2>",
        "<p>Flag rows split by the standard recorded on the record.</p>",
        _table(
            ["check", "rows"] + [f"recorded {b}" for b in RECORDED_STANDARDS],
            per_check,
        ),
        "<h2>Record status</h2>",
        _table(["status", "records"], sorted(result.status_counts.items())),
        "<h2>C4 swap: flagged bioprojects</h2>",
    ]
    flagged = [g for g in result.summaries if g.result == "flagged"]
    if not flagged:
        parts.append("<p>None.</p>")
    for g in flagged:
        parts.append(
            f"<h3>{e(g.bioproject)} / {e(g.drug)}</h3>"
            f"<p>n decidable {g.n_decidable}, agreement {g.agreement:.2f}, "
            f"swapped agreement {g.swapped_agreement:.2f}</p>"
        )
        rows = [
            [f"submitted {s}"] + [g.cells.get((s, i), 0) for i in IMPLIED]
            for s in SUBMITTED
        ]
        parts.append(_table([""] + [f"implied {i}" for i in IMPLIED], rows))
    if result.c7 is not None:
        parts += [
            "<h2>MIC calibration (C7)</h2>",
            "<p>Units (bioproject, species and drug) by C7 flag. Details in "
            "c7_units.csv.</p>",
            _table(["flag", "units"], list(calibration.flag_counts(result.c7).items())),
        ]
    if result.timeline is not None:
        shown = [u for u in result.timeline if u.verdict != "UNDECIDED"]
        parts += [
            "<h2>Breakpoint editions by period</h2>",
            "<p>Units (group, period, standard, organism and drug) by verdict. "
            "Details in edition_timeline.csv.</p>",
            _table(["verdict", "units"],
                   list(timeline.verdict_counts(result.timeline).items())),
            "<p>Units that are not UNDECIDED:</p>" if shown else
            "<p>Every unit is UNDECIDED.</p>",
        ]
        if shown:
            parts.append(
                _table(
                    ["group", "period", "standard", "organism", "drug", "n",
                     "fit no edition", "consistent editions", "verdict", "reason"],
                    [[u.group, u.period, u.standard, u.organism, u.drug,
                      u.n_records, u.n_no_edition, ";".join(u.consistent),
                      u.verdict, u.reason]
                     for u in shown],
                )
            )
    parts.append("</body></html>")
    return "\n".join(parts) + "\n"


def c7_record(c7: dict | None) -> dict:
    if c7 is None:
        return {"ran": False, "reason": "skipped: no --mic-reference given"}
    return {
        "ran": True,
        "reference_sources": calibration.reference_sources(c7["reference"]),
        "min_n": c7["min_n"],
        "thresholds": calibration.THRESHOLDS,
    }


def timeline_record(units: list | None, settings: dict | None) -> dict:
    settings = settings or {}
    dates = settings.get("edition_dates")
    record = {
        "ran": units is not None,
        "period_years": settings.get("period_years", timeline.DEFAULT_PERIOD_YEARS),
        "period_start": settings.get("period_start", timeline.DEFAULT_PERIOD_START),
        "edition_dates": (
            None if dates is None
            else {"path": str(dates), "sha256": sha256(dates)}
        ),
    }
    if units is None:
        record["reason"] = "skipped: no record has a readable test_year"
    return record


def run_record(records_path: Path, breakpoints_path: Path, table: Table,
               c7: dict | None = None, timeline_units: list | None = None,
               timeline_settings: dict | None = None) -> dict:
    record = {
        "package_version": __version__,
        "git_commit": git_commit(),
        "inputs": {
            "records": {"path": str(records_path), "sha256": sha256(records_path)},
            "breakpoints": {
                "path": str(breakpoints_path),
                "sha256": sha256(breakpoints_path),
            },
        },
        "breakpoints_loaded": table.versions_loaded(),
        "c4_thresholds": THRESHOLDS,
        "blank_standard": table.blank_standard,
        "sdd_mapping": table.sdd_mapping,
        "c7": c7_record(c7),
        "edition_timeline": timeline_record(timeline_units, timeline_settings),
        "timestamp_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    if c7 is not None:
        record["inputs"]["mic_reference"] = {
            "path": str(c7["path"]),
            "sha256": sha256(c7["path"]),
        }
    return record


def write_outputs(out: Path, result: RunResult, records_path: Path,
                  breakpoints_path: Path, table: Table,
                  c7: dict | None = None,
                  timeline_settings: dict | None = None) -> None:
    out.mkdir(parents=True, exist_ok=True)
    write_flags(out / "flags.csv", result)
    write_summary(out / "bioproject_summary.csv", result)
    (out / "report.html").write_text(render_html(result, table.sdd_mapping), encoding="utf-8")
    if result.c7 is not None:
        write_c7_units(out / "c7_units.csv", result.c7)
    if result.timeline is not None:
        write_timeline(out / "edition_timeline.csv", result.timeline)
    record = run_record(records_path, breakpoints_path, table, c7,
                        result.timeline, timeline_settings)
    (out / "run_record.json").write_text(
        json.dumps(record, indent=2) + "\n", encoding="utf-8"
    )
