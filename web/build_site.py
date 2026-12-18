"""Build the static web page into a folder (default _site).

Copies the page files, the EUCAST table and the made-up example, and zips
the label_audit package together with bridge.py so the browser can load
them into Pyodide. GitHub Pages serves the result; to try it locally:

    python web/build_site.py && python -m http.server -d _site 8000
"""

import csv
import html
import json
import os
import shutil
import tempfile
import time
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WEB = ROOT / "web"
PAGE_FILES = ("index.html", "style.css", "app.js", "worker.js",
              "breakpoints_eucast.csv", "example_records.csv", "example_genotypes.csv",
              "public_model.json")

sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "action"))
from label_audit import __version__  # noqa: E402
import run as ci  # noqa: E402
from label_audit.breakpoints import interpret, load_breakpoints  # noqa: E402
from label_audit.mic import parse_mic  # noqa: E402

# The labs in the made-up example whose results have problems. A pull request
# that adds their results to ci-demo/ is what the page's preview shows.
BAD_LABS = ("Demo Lab North", "Demo Lab South")


def bad_batch(path: Path) -> None:
    """Write the made-up example's North and South results to path."""
    with (WEB / "example_records.csv").open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(r for r in rows if r["bioproject"] in BAD_LABS)


def ci_preview() -> str:
    """HTML for the page: what the check says about a pull request adding the bad batch."""
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        shutil.copytree(ROOT / "ci-demo", root / "ci-demo")
        bad_batch(root / "ci-demo" / "new_batch.csv")
        out = ci.check(sorted((root / "ci-demo").glob("*.csv")), root, ci.BUNDLED_TABLE, "skip")
    e = html.escape
    rows, last = [], None
    for kind, loc, title, message in ci.items(out)[:6]:
        if loc.path != last:
            rows.append(f'<li class="pr-file">{e(loc.path)}</li>')
            last = loc.path
        rows.append(f'<li class="pr-line {kind}"><span class="ln">{loc.line}</span>'
                    f'<span class="msg"><b>{e(title)}.</b> {e(message)}</span></li>')
    status = "Passed" if out.passed else "Failed"
    return (f'<div class="pr-top"><span class="pr-status {status.lower()}">{status}</span>'
            f'<span><b>label-audit</b>: {e(ci.headline(out))}</span></div>'
            f'<ol class="pr-lines">{"".join(rows)}</ol>')


# The hero: four made-up isolates on a meropenem plate. The same check that
# runs on pull requests reads them, so the page shows what the tool says.
PLATE_ORGANISM, PLATE_DRUG, PLATE_VERSION = "Klebsiella pneumoniae", "meropenem", "16.1"
PLATE_CONCS = ("0.125", "0.25", "0.5", "1", "2", "4", "8", "16")
PLATE_ROWS = (("A", "0.5", "S"), ("B", "16", "S"), ("C", "4", "I"), ("D", "0.25", "R"))


def plate_rows() -> list[dict]:
    """Each plate row: its MIC, the lab's letter, what the MIC reads as and whether it is flagged."""
    rows = load_breakpoints(ci.BUNDLED_TABLE)
    row = next(r for r in rows if (r.standard, r.version, r.organism_group, r.drug)
               == ("EUCAST", PLATE_VERSION, PLATE_ORGANISM, PLATE_DRUG))
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        path = root / "plate.csv"
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(["record_id", "biosample", "bioproject", "organism", "drug",
                             "letter", "mic", "standard", "standard_version"])
            for name, mic, letter in PLATE_ROWS:
                writer.writerow([f"PLATE-{name}", f"PLATE-{name}", "Demo plate", PLATE_ORGANISM,
                                 PLATE_DRUG, letter, mic, "EUCAST", PLATE_VERSION])
        out = ci.check([path], root, ci.BUNDLED_TABLE, "skip")
    if out.errors:
        raise SystemExit(f"build_site: plate check failed: {out.errors}")
    flagged = {record.biosample for _, _, record in out.problems}
    return [{"name": name, "mic": mic, "letter": letter,
             "reads": interpret(parse_mic(mic), row).category,
             "flagged": f"PLATE-{name}" in flagged}
            for name, mic, letter in PLATE_ROWS]


ICON_OK = ('<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M3.5 8.5l3 3 6-7" fill="none" '
           'stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"/></svg>')
ICON_FLAG = ('<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M4 14V2.5m0 0h7.5l-1.8 3 1.8 3H4" '
             'fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" '
             'stroke-linejoin="round"/></svg>')


def plate() -> str:
    """HTML for the hero's plate, its text alternative and its caption."""
    rows = plate_rows()
    concs = [float(c) for c in PLATE_CONCS]
    head = ['<span class="pl-unit">mg/L</span>']
    head += [f'<span class="pl-conc{" alt" if i % 2 else ""}">{c}</span>'
             for i, c in enumerate(PLATE_CONCS)]
    head += ['<span class="pl-h first">Lab wrote</span>', '<span class="pl-h">MIC reads</span>',
             '<span class="pl-h"></span>']
    body, said = [], []
    for i, r in enumerate(rows):
        mic = float(r["mic"])
        wells = "".join(
            f'<span class="well {"g" if c < mic else "c"}{" mic" if c == mic else ""}"></span>'
            for c in concs)
        verdict = (f'<span class="pl-v bad">{ICON_FLAG}<span>Flagged</span></span>' if r["flagged"]
                   else f'<span class="pl-v ok">{ICON_OK}<span>Fits</span></span>')
        body.append(
            f'<div class="pl-row{" bad" if r["flagged"] else ""}" style="--row:{i}">'
            f'<span class="pl-name">{r["name"]}</span>{wells}'
            f'<span class="pl-a lab"><span class="letter {r["letter"]}">{r["letter"]}</span></span>'
            f'<span class="pl-a reads"><span class="letter {r["reads"]}">{r["reads"]}</span></span>'
            f'<span class="pl-a say">{verdict}</span></div>')
        said.append(f'<li>Row {r["name"]}: MIC {r["mic"]} mg/L. The lab wrote {r["letter"]}. '
                    f'Under EUCAST {PLATE_VERSION} the MIC reads {r["reads"]}. '
                    f'{"Flagged" if r["flagged"] else "Fits"}.</li>')
    bad = [r["name"] for r in rows if r["flagged"]]
    named = " and ".join(bad)
    if len(bad) == 1:
        found = f"Row {named} has a letter its MIC can't give under EUCAST {PLATE_VERSION}, so label-audit flags it."
    else:
        found = (f"Rows {named} have letters their MICs can't give under EUCAST {PLATE_VERSION}, "
                 "so label-audit flags them.")
    caption = f"Growth stops at each isolate's MIC. {found}"
    return (f'<div class="pl-top"><b>Meropenem, <i>K. pneumoniae</i></b>'
            f'<span>EUCAST {PLATE_VERSION}</span></div>'
            f'<div class="plate" aria-hidden="true"><span class="pl-body"></span>'
            f'<span class="pl-reader"></span>{"".join(head)}{"".join(body)}</div>'
            f'<ul class="sr-only">{"".join(said)}</ul>'
            f'<figcaption>{html.escape(caption)}</figcaption>')


# Files the page loads by name. Each gets ?v=<build id> so a browser that
# cached an older version fetches the new one.
CACHED = {
    "index.html": ('href="style.css"', 'src="app.js"'),
    "app.js": ('new Worker("worker.js")', 'fetch("example_records.csv")',
               'fetch("example_genotypes.csv")', 'fetch("version.json")'),
    "worker.js": ('fetch("label_audit.zip")', 'fetch("breakpoints_eucast.csv")',
                  'fetch("public_model.json")'),
}


def _bust_caches(out: Path) -> None:
    build_id = (os.environ.get("GITHUB_SHA") or str(int(time.time())))[:10]
    for name, needles in CACHED.items():
        path = out / name
        text = path.read_text(encoding="utf-8")
        for needle in needles:
            if needle not in text:
                raise SystemExit(f"build_site: {needle!r} not found in {name}")
            quote = needle[-2] if needle.endswith(")") else needle[-1]
            body = needle[:-2] if needle.endswith(")") else needle[:-1]
            tail = needle[-1] if needle.endswith(")") else ""
            text = text.replace(needle, f"{body}?v={build_id}{quote}{tail}")
        path.write_text(text, encoding="utf-8")


def build(out: Path) -> None:
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    for name in PAGE_FILES:
        shutil.copy2(WEB / name, out / name)
    page = out / "index.html"
    text = page.read_text(encoding="utf-8")
    if "<!-- CI_PREVIEW -->" not in text:
        raise SystemExit("build_site: <!-- CI_PREVIEW --> not found in index.html")
    if "<!-- PLATE -->" not in text:
        raise SystemExit("build_site: <!-- PLATE --> not found in index.html")
    text = text.replace("<!-- PLATE -->", plate())
    page.write_text(text.replace("<!-- CI_PREVIEW -->", ci_preview()), encoding="utf-8")
    demo = ci.check(sorted((ROOT / "ci-demo").glob("*.csv")), ROOT, ci.BUNDLED_TABLE, "skip")
    (out / "badge.svg").write_text(ci.badge_svg(demo), encoding="utf-8")
    (out / "badge.json").write_text(ci.badge_json(demo), encoding="utf-8")
    _bust_caches(out)
    with zipfile.ZipFile(out / "label_audit.zip", "w", zipfile.ZIP_DEFLATED) as zf:
        for path in sorted((ROOT / "src" / "label_audit").rglob("*.py")):
            zf.write(path, path.relative_to(ROOT / "src"))
        # GitHub Actions sets GITHUB_SHA; the run record then names the commit.
        commit = os.environ.get("GITHUB_SHA", "")
        if commit:
            zf.writestr("label_audit/_commit.txt", commit + "\n")
        else:
            zf.write(ROOT / "src" / "label_audit" / "_commit.txt", "label_audit/_commit.txt")
        zf.write(WEB / "bridge.py", "bridge.py")
        zf.write(WEB / "learned.py", "learned.py")
        zf.write(WEB / "impact.py", "impact.py")
        zf.write(WEB / "genome.py", "genome.py")
        zf.write(WEB / "adjudication.py", "adjudication.py")
    (out / "version.json").write_text(json.dumps({"version": __version__}) + "\n")
    print(f"built {out} (label-audit {__version__})")


if __name__ == "__main__":
    build(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "_site")
