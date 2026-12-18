"""Run label-audit's rule checks on data files in a repository.

Used by action.yml, the GitHub Action. It also runs on its own:

    python action/run.py --files "data/*.csv" --summary summary.md --badge badge.svg

It reads every file the patterns match (NCBI BioSample antibiogram tables or
label-audit records files), runs checks C1 to C6 on all of them together, and
then:

- prints GitHub annotations, so each problem shows on its line in the pull
  request's changed files;
- writes a Markdown summary for the job page, and the same summary as a pull
  request comment, updated in place on each push;
- writes a badge (SVG) and a shields.io endpoint file;
- exits 1 when there are problems, unless told not to.

C3 (a letter from an older table) is a note, not a problem: the letter was
right when it was written. Nothing is sent anywhere except the comment, which
goes to the repository's own pull request through GitHub's API.
"""

import argparse
import csv
import glob
import json
import os
import sys
import tempfile
import urllib.error
import urllib.request
from collections import Counter, defaultdict
from dataclasses import dataclass, field, replace
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "web"))

from label_audit import __version__  # noqa: E402
from label_audit.breakpoints import load_breakpoints  # noqa: E402
from label_audit.checks import run_all  # noqa: E402
from label_audit.checks.common import Table  # noqa: E402
from label_audit.ncbi import (  # noqa: E402
    _sniff_delimiter,
    drop_reason,
    header_key,
    import_ncbi,
    next_record_id,
)
from label_audit.records import REQUIRED, load_records  # noqa: E402

BUNDLED_TABLE = ROOT / "web" / "breakpoints_eucast.csv"
MARKER = "<!-- label-audit-ci -->"
MAX_ANNOTATIONS = 10          # GitHub shows at most 10 errors per step
MAX_ROWS = 15                 # problem rows in the summary
NOTE_CODES = {"C3_OLD_EDITION"}
WHAT = {
    "C1_LETTER_MIC": ("Letter contradicts the MIC",
                      "The MIC reads as a different letter under the table the record names."),
    "C2_NO_EDITION": ("No table explains the letter",
                      "No EUCAST edition from 2009 to 2026 gives this letter for this MIC."),
    "C4_SWAP": ("S and R look reversed",
                "Most of this lab's letters for this drug fit only if S and R are swapped."),
    "C5_DUPLICATE": ("Same isolate, different answers",
                     "One isolate and drug has two results that disagree."),
    "C6_FORMAT": ("Can't be read", "The letter or the MIC can't be parsed."),
    "C3_OLD_EDITION": ("Letter from an older table",
                       "Right under an older EUCAST edition, not the current one. A note, not a problem."),
}
WORD = {"S": "S", "I": "I", "R": "R"}


@dataclass
class Located:
    path: str
    line: int


@dataclass
class Outcome:
    files: list[str]
    n_results: int = 0
    n_checked: int = 0
    problems: list = field(default_factory=list)     # (flag, Located, record)
    notes: list = field(default_factory=list)
    swaps: list = field(default_factory=list)        # dicts per reversed lab and drug
    errors: list = field(default_factory=list)       # (path, message)
    table_versions: str = ""

    @property
    def n_problem_results(self) -> int:
        return len({f.record_id for f, _, _ in self.problems})

    @property
    def n_note_results(self) -> int:
        return len({f.record_id for f, _, _ in self.notes})

    @property
    def passed(self) -> bool:
        return not self.problems and not self.errors


def is_records_file(path: Path) -> bool:
    with path.open(encoding="utf-8-sig", errors="replace") as handle:
        header = handle.readline()
    names = {n.strip().strip('"').lower() for n in header.replace("\t", ",").split(",")}
    return all(c in names for c in REQUIRED)


def _records_lines(path: Path) -> dict[str, int]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        return {(row.get("record_id") or "").strip(): reader.line_num for row in reader}


def _ncbi_lines(path: Path) -> dict[str, int]:
    """record_id -> line, rebuilding the ids the NCBI import gives each kept row."""
    lines, used, per_pair = {}, set(), Counter()
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter=_sniff_delimiter(path))
        columns = {}
        for name in reader.fieldnames or []:
            columns.setdefault(header_key(name), name)
        for raw in reader:
            row = {key: (raw.get(name) or "") for key, name in columns.items()}
            if drop_reason(row) is not None:
                continue
            rid = next_record_id(row["biosample"].strip(), row["antibiotic"].strip().lower(),
                                 per_pair, used)
            lines[rid] = reader.line_num
    return lines


def expand(patterns: str, root: Path) -> list[Path]:
    found = []
    for pattern in patterns.replace(",", "\n").split():
        for name in sorted(glob.glob(str(root / pattern), recursive=True)):
            p = Path(name)
            if p.is_file() and p not in found:
                found.append(p)
    return found


def check(paths: list[Path], root: Path, table_path: Path, blank_standard: str) -> Outcome:
    out = Outcome(files=[str(p.relative_to(root)) for p in paths])
    table = Table(load_breakpoints(table_path), blank_standard, "as-i")
    versions = sorted({r.version for r in table.rows if r.standard == "EUCAST"},
                      key=lambda v: [int(x) if x.isdigit() else x for x in v.split(".")])
    if versions:
        out.table_versions = f"EUCAST {versions[0]} to {versions[-1]}"
    records, where = [], {}
    with tempfile.TemporaryDirectory() as tmp:
        for i, path in enumerate(paths):
            rel = str(path.relative_to(root))
            try:
                if is_records_file(path):
                    loaded, lines = load_records(path), _records_lines(path)
                else:
                    converted = Path(tmp) / f"{i}.csv"
                    import_ncbi(path, converted)
                    loaded, lines = load_records(converted), _ncbi_lines(path)
            except Exception as exc:        # a file the package can't read
                out.errors.append((rel, str(exc).replace(str(path), rel)))
                continue
            for rec in loaded:
                key = f"{rel}::{rec.record_id}"
                where[key] = Located(rel, lines.get(rec.record_id, 1))
                records.append(replace(rec, record_id=key))
    out.n_results = len(records)
    if not records:
        return out
    result = run_all(records, table)
    out.n_checked = result.status_counts.get("checkable", 0)
    by_id = {r.record_id: r for r in records}
    for f in result.flags:
        item = (f, where[f.record_id], by_id[f.record_id])
        (out.notes if f.check in NOTE_CODES or f.level != "flag" else out.problems).append(item)
    for g in result.summaries:
        if g.result == "flagged":
            first = min((loc for f, loc, _ in out.problems if f.check == "C4_SWAP"
                         and f.bioproject == g.bioproject and f.drug == g.drug),
                        key=lambda loc: (loc.path, loc.line), default=None)
            out.swaps.append({"lab": g.bioproject, "drug": g.drug, "n": g.n_decidable,
                              "agreement": g.agreement, "swapped": g.swapped_agreement,
                              "at": first})
    return out


def _esc(text: str) -> str:
    """Escape for a GitHub workflow command."""
    return str(text).replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A")


def _prop(text: str) -> str:
    return _esc(text).replace(":", "%3A").replace(",", "%2C")


def _pct(x) -> str:
    return "n/a" if x is None else f"{100 * x:.0f}%"


def _letter(text: str) -> str:
    return text if text else "blank"


def items(out: Outcome) -> list[tuple[str, Located, str, str]]:
    """(kind, where, title, message) for each thing worth showing on a line.

    Errors first: unreadable files, then each lab whose S and R look reversed
    (once, on its first line), then every other result with a problem. Notes
    (letters from an older table) last.
    """
    def message(f, rec) -> str:
        letter = _letter(f.submitted_letter)
        if f.check == "C1_LETTER_MIC" and f.implied_letter:
            return (f"{rec.biosample}, {f.drug}: MIC {f.mic} reads as {f.implied_letter} under "
                    f"{f.standard} {f.version}, but the letter is \"{letter}\".")
        if f.check == "C5_DUPLICATE":
            return f"{rec.biosample}, {f.drug}: tested more than once, and the results disagree."
        if f.check == "C6_FORMAT":
            return f"{rec.biosample}, {f.drug}: {reason(f, out)}."
        return f"{rec.biosample}, {f.drug}: letter \"{letter}\", MIC {f.mic}. {reason(f, out)}."

    found = []
    for path, message_ in out.errors:
        found.append(("error", Located(path, 1), "File not read", message_))
    for s in out.swaps:
        if s["at"]:
            found.append(("error", s["at"], "S and R look reversed",
                          f"{s['lab']}, {s['drug']}: {s['n']} results. As written {_pct(s['agreement'])} "
                          f"of letters fit their MICs. With S and R swapped, {_pct(s['swapped'])} do."))
    seen = swapped_ids(out)
    for f, loc, rec in sorted(out.problems, key=lambda x: (x[1].path, x[1].line)):
        if f.record_id in seen:
            continue
        seen.add(f.record_id)
        found.append(("error", loc, WHAT.get(f.check, (f.check, ""))[0], message(f, rec)))
    for f, loc, rec in sorted(out.notes, key=lambda x: (x[1].path, x[1].line)):
        found.append(("notice", loc, "Letter from an older table", message(f, rec)))
    return found


def annotations(out: Outcome) -> list[str]:
    lines, count = [], Counter()
    for kind, loc, title, message in items(out):
        count[kind] += 1
        if count[kind] <= MAX_ANNOTATIONS:
            lines.append(f"::{kind} file={_prop(loc.path)},line={loc.line},"
                         f"title={_prop('label-audit: ' + title)}::{_esc(message)}")
    return lines


def headline(out: Outcome) -> str:
    n_files = len(out.files)
    files = f"{n_files} file" + ("" if n_files == 1 else "s")
    if out.errors and not out.n_results:
        return f"could not read {files}"
    if out.passed:
        return f"passed, {out.n_checked:,} results checked in {files}"
    n = out.n_problem_results + len(out.errors)
    return f"{n:,} result{'s' if n != 1 else ''} with problems in {files}"


def reason(f, out: Outcome) -> str:
    """The check's reason, without the file prefix added to keep ids unique."""
    text = f.reason
    for rel in out.files:
        text = text.replace(f"{rel}::", "")
    return text


def swapped_ids(out: Outcome) -> set:
    """Results already shown as part of a lab whose S and R look reversed."""
    return {f.record_id for f, _, _ in out.problems if f.check == "C4_SWAP"}


def _md_cell(text) -> str:
    return str(text).replace("|", "\\|").replace("\n", " ")


def summary_markdown(out: Outcome, repo_url: str = "", sha: str = "") -> str:
    def link(loc: Located) -> str:
        label = f"{loc.path}:{loc.line}"
        if repo_url and sha:
            return f"[{label}]({repo_url}/blob/{sha}/{loc.path}#L{loc.line})"
        return label

    md = [MARKER, f"### label-audit: {headline(out)}", ""]
    md.append(f"{out.n_results:,} results read, {out.n_checked:,} checked against "
              f"{out.table_versions or 'the breakpoint table'}, "
              f"{out.n_problem_results:,} with problems, {out.n_note_results:,} with notes.")
    md.append("")
    for path, message in out.errors:
        md.append(f"- Could not read `{_md_cell(path)}`: {_md_cell(message)}")
    if out.errors:
        md.append("")
    if out.swaps:
        md.append("**Labs whose S and R look reversed**")
        md.append("")
        for s in out.swaps:
            at = f" (from {link(s['at'])})" if s["at"] else ""
            md.append(f"- {_md_cell(s['lab'])}, {_md_cell(s['drug'])}: {s['n']} results{at}. "
                      f"As written, {_pct(s['agreement'])} of letters fit their MICs. "
                      f"With S and R swapped, {_pct(s['swapped'])} do.")
        md.append("")
    counts = Counter()
    for f, _, _ in out.problems + out.notes:
        counts[f.check] += 1
    if counts:
        md += ["| Check | Results | What it means |", "|---|---:|---|"]
        for code in ("C1_LETTER_MIC", "C2_NO_EDITION", "C4_SWAP", "C5_DUPLICATE",
                     "C6_FORMAT", "C3_OLD_EDITION"):
            if counts[code]:
                title, what = WHAT[code]
                md.append(f"| {title} | {counts[code]:,} | {what} |")
        md.append("")
    rows, seen = [], swapped_ids(out)
    for f, loc, rec in sorted(out.problems, key=lambda x: (x[1].path, x[1].line)):
        if f.record_id in seen:
            continue
        seen.add(f.record_id)
        rows.append((loc, rec, f))
    if rows:
        title = "Other results with problems" if out.swaps else "Results with problems"
        md += [f"<details open><summary>{title}</summary>", "",
               "| Where | Lab | Isolate | Drug | Letter | MIC | MIC reads as | Why |",
               "|---|---|---|---|---|---|---|---|"]
        for loc, rec, f in rows[:MAX_ROWS]:
            md.append(f"| {link(loc)} | {_md_cell(f.bioproject)} | {_md_cell(rec.biosample)} | "
                      f"{_md_cell(f.drug)} | {_md_cell(_letter(f.submitted_letter))} | {_md_cell(f.mic)} | "
                      f"{_md_cell(f.implied_letter or '')} | {_md_cell(reason(f, out))} |")
        if len(rows) > MAX_ROWS:
            md.append(f"| | | | | | | | and {len(rows) - MAX_ROWS:,} more |")
        md += ["", "</details>", ""]
    md.append(f"<sub>label-audit {__version__}. Rules only, the same checks as the web page. "
              "Nothing was uploaded: the check ran on this workflow's runner.</sub>")
    return "\n".join(md) + "\n"


def badge_svg(out: Outcome) -> str:
    left = "label-audit"
    if out.passed:
        right, color = "passing", "#1f883d"
    else:
        n = out.n_problem_results + len(out.errors)
        right, color = f"{n} problem{'s' if n != 1 else ''}", "#cf222e"
    lw, rw = 6.6 * len(left) + 12, 6.6 * len(right) + 12
    w = lw + rw
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w:.0f}" height="20" role="img" '
        f'aria-label="{left}: {right}"><title>{left}: {right}</title>'
        f'<clipPath id="r"><rect width="{w:.0f}" height="20" rx="3"/></clipPath>'
        f'<g clip-path="url(#r)"><rect width="{lw:.0f}" height="20" fill="#24292f"/>'
        f'<rect x="{lw:.0f}" width="{rw:.0f}" height="20" fill="{color}"/></g>'
        f'<g fill="#fff" text-anchor="middle" font-family="Verdana,Geneva,DejaVu Sans,sans-serif" '
        f'font-size="11"><text x="{lw / 2:.1f}" y="14">{left}</text>'
        f'<text x="{lw + rw / 2:.1f}" y="14">{right}</text></g></svg>\n'
    )


def badge_json(out: Outcome) -> str:
    if out.passed:
        message, color = "passing", "success"
    else:
        n = out.n_problem_results + len(out.errors)
        message, color = f"{n} problem{'s' if n != 1 else ''}", "critical"
    return json.dumps({"schemaVersion": 1, "label": "label-audit", "message": message,
                       "color": color}) + "\n"


def _api(method: str, url: str, token: str, body: dict | None = None):
    data = json.dumps(body).encode() if body is not None else None
    req = urllib.request.Request(url, data=data, method=method, headers={
        "Authorization": f"Bearer {token}", "Accept": "application/vnd.github+json",
        "X-GitHub-Api-Version": "2022-11-28", "User-Agent": "label-audit-action"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        return json.loads(resp.read() or b"null")


def comment(markdown: str, env=os.environ, api=_api) -> str:
    """Create or update the pull request comment. Returns what happened."""
    token = env.get("INPUT_GITHUB_TOKEN") or env.get("GITHUB_TOKEN")
    event_path = env.get("GITHUB_EVENT_PATH")
    if not token or not event_path or not Path(event_path).exists():
        return "skipped: no token or event"
    event = json.loads(Path(event_path).read_text(encoding="utf-8"))
    number = (event.get("pull_request") or {}).get("number")
    if not number:
        return "skipped: not a pull request"
    base = f"{env.get('GITHUB_API_URL', 'https://api.github.com')}/repos/{env['GITHUB_REPOSITORY']}"
    try:
        existing = api("GET", f"{base}/issues/{number}/comments?per_page=100", token) or []
        mine = [c for c in existing if MARKER in (c.get("body") or "")
                and (c.get("user") or {}).get("type") == "Bot"]
        if mine:
            api("PATCH", f"{base}/issues/comments/{mine[-1]['id']}", token, {"body": markdown})
            return "updated"
        api("POST", f"{base}/issues/{number}/comments", token, {"body": markdown})
        return "created"
    except urllib.error.HTTPError as exc:
        return f"skipped: GitHub answered {exc.code}"


def _truthy(text: str) -> bool:
    return str(text).strip().lower() in ("1", "true", "yes", "on")


def main(argv=None, env=os.environ) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--files", default=env.get("INPUT_FILES", ""))
    p.add_argument("--breakpoints", default=env.get("INPUT_BREAKPOINTS", ""))
    p.add_argument("--blank-standard", default=env.get("INPUT_BLANK_STANDARD", "skip"),
                   choices=["skip", "eucast"])
    p.add_argument("--fail", default=env.get("INPUT_FAIL_ON_PROBLEMS", "true"))
    p.add_argument("--comment", default=env.get("INPUT_COMMENT", "false"))
    p.add_argument("--badge", default=env.get("INPUT_BADGE", ""))
    p.add_argument("--summary", default=env.get("GITHUB_STEP_SUMMARY", ""))
    p.add_argument("--root", default=env.get("GITHUB_WORKSPACE", "."))
    args = p.parse_args(argv)

    root = Path(args.root).resolve()
    paths = expand(args.files, root)
    if not paths:
        print(f"::error title=label-audit::No files match {_esc(args.files)!s}")
        return 1
    table = BUNDLED_TABLE
    tmp = None
    if args.breakpoints:
        import adjudication
        tmp = tempfile.TemporaryDirectory()
        table = Path(tmp.name) / "breakpoints.csv"
        adjudication.merge_tables(BUNDLED_TABLE, root / args.breakpoints, table)
    out = check(paths, root, table, args.blank_standard)

    for line in annotations(out):
        print(line)
    server = env.get("GITHUB_SERVER_URL", "https://github.com")
    repo = env.get("GITHUB_REPOSITORY", "")
    sha = (json.loads(Path(env["GITHUB_EVENT_PATH"]).read_text()).get("pull_request", {})
           .get("head", {}).get("sha") if env.get("GITHUB_EVENT_PATH")
           and Path(env["GITHUB_EVENT_PATH"]).exists() else None) or env.get("GITHUB_SHA", "")
    md = summary_markdown(out, f"{server}/{repo}" if repo else "", sha)
    if args.summary:
        with open(args.summary, "a", encoding="utf-8") as handle:
            handle.write(md)
    else:
        print(md)
    if args.badge:
        badge = Path(args.badge)
        badge.parent.mkdir(parents=True, exist_ok=True)
        badge.write_text(badge_svg(out), encoding="utf-8")
        badge.with_suffix(".json").write_text(badge_json(out), encoding="utf-8")
    if _truthy(args.comment):
        print(f"label-audit: pull request comment {comment(md, env)}")
    if env.get("GITHUB_OUTPUT"):
        with open(env["GITHUB_OUTPUT"], "a", encoding="utf-8") as handle:
            handle.write(f"problems={out.n_problem_results}\nresults={out.n_results}\n"
                         f"checked={out.n_checked}\npassed={'true' if out.passed else 'false'}\n")
    print(f"label-audit: {out.n_results} results, {out.n_checked} checked, "
          f"{out.n_problem_results} with problems, {out.n_note_results} with notes")
    if tmp:
        tmp.cleanup()
    return 0 if out.passed or not _truthy(args.fail) else 1


if __name__ == "__main__":
    sys.exit(main())
