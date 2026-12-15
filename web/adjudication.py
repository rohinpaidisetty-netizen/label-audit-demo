"""Breakpoint currency per lab, custom breakpoint tables, and the
adjudication report.

Which table is each lab using? For every lab and testing standard, each
result whose letter tells editions apart is matched against every edition
(the same test as C2). The editions that fit the most of those results are
the lab's best fit. Without test dates this can't say a lab was late, only
which tables its letters follow.
"""

import csv
import hashlib
import html
import io
import re
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

from label_audit import __version__
from label_audit.breakpoints import load_breakpoints
from label_audit.checks.common import Table, checkable, effective_standard, version_key
from label_audit.checks.swap import THRESHOLDS
from label_audit.timeline import admitting

MIN_DISCRIMINATING = 5
GOOD_FIT = 0.9
COLUMNS = ("standard", "version", "organism_group", "drug", "s_le", "r_gt", "r_ge", "source")


def sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# Custom breakpoint tables

def template_csv() -> str:
    """An empty table in label-audit's format, for a customer to fill."""
    buf = io.StringIO()
    csv.writer(buf, lineterminator="\n").writerow(COLUMNS)
    return buf.getvalue()


def merge_tables(base: Path, user: Path, out: Path) -> dict:
    """Check a user's breakpoint table and write it after the EUCAST rows.

    Raises the loader's own error, with the user's file named, when the
    table is unusable or repeats a row the EUCAST table already has.
    """
    rows = load_breakpoints(user)          # validates columns and values
    standards = sorted({r.standard for r in rows})
    text_base = Path(base).read_text(encoding="utf-8")
    text_user = Path(user).read_text(encoding="utf-8-sig")
    user_lines = text_user.splitlines()
    out.write_text(text_base.rstrip("\n") + "\n" + "\n".join(user_lines[1:]) + "\n",
                   encoding="utf-8")
    load_breakpoints(out)                  # catches rows that repeat EUCAST ones
    versions = defaultdict(set)
    for r in rows:
        versions[r.standard].add(r.version)
    return {"rows": len(rows), "standards": standards,
            "versions": {s: sorted(v) for s, v in versions.items()},
            "sha256": sha256(user)}


# ---------------------------------------------------------------------------
# Which table is each lab using?

def lab_editions(records, table: Table) -> list[dict]:
    per = defaultdict(lambda: {"n": 0, "disc": 0, "no_fit": 0, "fit": Counter(), "has": Counter()})
    memo: dict = {}
    for rec in records:
        if not checkable(rec, table):
            continue
        standard = effective_standard(rec, table)
        rows = table.editions(standard, rec.drug, rec.organism)
        if len(rows) < 2:
            continue
        unit = per[(rec.bioproject, standard)]
        unit["n"] += 1
        key = (standard, rec.drug.casefold(), rec.organism.casefold(), rec.mic.sign,
               rec.mic.value, rec.letter, getattr(rec, "sdd", False))
        if key not in memo:                 # the same reading always gives the same answer
            memo[key] = (admitting(rec, rows, table), frozenset(r.version for r in rows))
        fits, versions = memo[key]
        if not fits:
            unit["no_fit"] += 1             # an error, not a table choice
            continue
        if fits == versions:
            continue                        # doesn't tell editions apart
        unit["disc"] += 1
        for v in versions:
            unit["has"][v] += 1
            unit["fit"][v] += v in fits
    out = []
    for (lab, standard), u in per.items():
        all_versions = {r.version: r for r in table.rows if r.standard == standard}
        order = sorted(all_versions, key=version_key)
        newest = order[-1] if order else None
        row = {"bioproject": lab, "standard": standard, "n": u["n"],
               "n_discriminating": u["disc"], "n_no_fit": u["no_fit"], "newest": newest}
        if u["no_fit"] >= MIN_DISCRIMINATING and u["no_fit"] >= 0.2 * u["n"]:
            row.update(verdict="many letters fit no table", best=[], best_share=None,
                       newest_share=None)
            out.append(row)
            continue
        if u["disc"] < MIN_DISCRIMINATING:
            row.update(verdict="too few results that tell tables apart", best=[], best_share=None,
                       newest_share=None)
            out.append(row)
            continue
        shares = {v: u["fit"][v] / u["has"][v] for v in u["has"] if u["has"][v]}
        top = max(shares.values())
        best = [v for v in order if v in shares and shares[v] >= top - 1e-9]
        newest_share = shares.get(newest)
        if top < GOOD_FIT:
            verdict = "fits no single table well"
        elif newest in best:
            verdict = "current table"
        else:
            verdict = "older table"
        row.update(verdict=verdict, best=best, best_share=top, newest_share=newest_share,
                   best_from=_date(all_versions, best[0]), best_to=_date(all_versions, best[-1]))
        out.append(row)
    rank = {"older table": 0, "many letters fit no table": 1, "fits no single table well": 2,
            "current table": 3}
    out.sort(key=lambda r: (rank.get(r["verdict"], 3), -r["n_discriminating"], r["bioproject"]))
    return out


def _date(rows_by_version: dict, version: str) -> str | None:
    m = re.search(r"valid from (\d{4})", rows_by_version[version].source or "")
    return m.group(1) if m else None


# ---------------------------------------------------------------------------
# Adjudication report

def _e(x) -> str:
    return html.escape(str(x))


def _span(versions: list) -> str:
    if not versions:
        return "–"
    return versions[0] if len(versions) == 1 else f"{versions[0]} to {versions[-1]}"


CHECK_NAMES = {
    "C1_LETTER_MIC": "Letter contradicts the MIC (C1)",
    "C2_NO_EDITION": "No edition explains the letter (C2)",
    "C3_OLD_EDITION": "Letter from an old table (C3, information)",
    "C4_SWAP": "S and R look reversed (C4)",
    "C5_DUPLICATE": "Same isolate, different answers (C5)",
    "C6_FORMAT": "Can't be read (C6)",
    "G1_GENE_CONFLICT": "Genome: resistance gene, but letter S",
    "AI_UNUSUAL": "Learned check: unusual letter for this MIC",
}


def _pct(x) -> str:
    return "–" if x is None else f"{100 * x:.0f}%"


def report_html(ctx: dict) -> str:
    """One printable page documenting how every label was checked."""
    d = ctx["data"]
    when = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    tables = "".join(
        f"<tr><td>{_e(t['name'])}</td><td>{_e(', '.join(t['standards']))}</td>"
        f"<td>{_e(t['versions'])}</td><td class='mono'>{_e(t['sha256'][:16])}…</td></tr>"
        for t in ctx["tables"])
    checks = "".join(
        f"<tr><td>{_e(c['name'])}</td><td class='num'>{c['records']:,}</td>"
        f"<td class='num'>{c['rows']:,}</td></tr>" for c in ctx["checks"])
    labs = "".join(
        f"<tr><td>{_e(l['bioproject'])}</td><td>{_e(l['standard'])}</td>"
        f"<td class='num'>{l['n_discriminating']:,}</td>"
        f"<td>{_e(_span(l['best']))}</td>"
        f"<td class='num'>{_pct(l['best_share'])}</td><td class='num'>{_pct(l['newest_share'])}</td>"
        f"<td>{_e(l['verdict'])}</td></tr>" for l in ctx["lab_editions"][:40])
    ai = d.get("ai") or {}
    gen = d.get("genome")
    status = ", ".join(f"{k}: {v:,}" for k, v in sorted(d["status_counts"].items()))
    genome_line = (
        f"<li><b>Genome cross-check.</b> Genotypes from {_e(ctx['genotypes_name'])} "
        f"(sha256 {_e(ctx['genotypes_sha'][:16])}…), matched by BioSample. A result is flagged "
        f"when a listed gene that usually makes the drug fail is present and the letter is S. "
        f"Partial genes and OXA-48-like genes for meropenem are excluded, and a missing gene is "
        f"never used as evidence. {gen['n_conflicts']:,} conflicts; of rule flags the genome "
        f"could settle, {gen['supports_mic']:,} side with the MIC and {gen['supports_letter']:,} "
        f"with the letter.</li>" if gen else
        "<li><b>Genome cross-check.</b> Not run: no genotype file was supplied.</li>")
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>Label adjudication report</title>
<style>
body{{font:11pt/1.45 system-ui,-apple-system,"Segoe UI",sans-serif;color:#17201d;max-width:800px;margin:32px auto;padding:0 24px}}
h1{{font-size:20pt;margin:0 0 4px}} h2{{font-size:13pt;margin:22px 0 6px;border-bottom:1px solid #d8dedb;padding-bottom:4px}}
p,li{{margin:4px 0}} table{{border-collapse:collapse;width:100%;font-size:9.5pt;margin:6px 0}}
th,td{{text-align:left;padding:4px 6px;border-bottom:1px solid #e6eae8;vertical-align:top}}
th{{background:#f3f5f4}} .num{{text-align:right;font-variant-numeric:tabular-nums}}
.mono{{font-family:ui-monospace,Menlo,monospace;font-size:9pt}} .muted{{color:#56625d}}
.sign{{display:grid;grid-template-columns:1fr 1fr;gap:28px;margin-top:28px}}
.sign div{{border-top:1px solid #17201d;padding-top:4px;font-size:9.5pt}}
@media print{{body{{margin:0;max-width:none}} .noprint{{display:none}}}}
</style></head><body>
<p class="noprint muted">Use your browser's Print command to save this page as a PDF.</p>
<h1>Label adjudication report</h1>
<p class="muted">Generated {when} by label-audit {_e(__version__)}
(commit {_e((ctx['commit'] or 'unknown')[:12])}). Everything ran in the browser; no data left the computer.</p>

<h2>1. Input</h2>
<table><tr><th>File</th><td>{_e(ctx['input_name'])}</td></tr>
<tr><th>sha256</th><td class="mono">{_e(ctx['input_sha'])}</td></tr>
<tr><th>Format</th><td>{_e(d['input_format'])}</td></tr>
<tr><th>Results</th><td>{d['n_records']:,} from {d['n_labs']:,} labs</td></tr>
<tr><th>Status</th><td>{_e(status)}</td></tr></table>

<h2>2. Breakpoint tables</h2>
<table><tr><th>Table</th><th>Standards</th><th>Editions</th><th>sha256</th></tr>{tables}</table>
<p>Results that name no testing standard were {_e('read as EUCAST' if ctx['blank_standard'] == 'eucast' else 'not checked by the rules')}.</p>

<h2>3. How each label was adjudicated</h2>
<ol>
<li><b>Letter against MIC, named edition (C1).</b> When the record names an edition, the MIC is read under it; a letter it cannot give is flagged.</li>
<li><b>No edition explains the letter (C2).</b> The MIC is read under every edition of the record's standard; a letter none of them gives is flagged.</li>
<li><b>Older table (C3, information).</b> The letter fits an older edition but not the newest.</li>
<li><b>Reversed S and R (C4).</b> Per lab and drug with at least {THRESHOLDS['min_n']} results that can be decided: flagged when agreement is {THRESHOLDS['max_agreement']:.2f} or lower and agreement after swapping S and R is {THRESHOLDS['min_swapped_agreement']:.2f} or higher. Thresholds were fixed before any data were seen.</li>
<li><b>Duplicates (C5)</b> and <b>unreadable values (C6)</b>.</li>
<li><b>Learned check.</b> Per standard, organism and drug, logistic regressions on log2 MIC for P(not S) and P(R), with no breakpoint table. Cross-validation grouped by lab, labs weighted equally, flags by confident learning (Northcutt, Jiang and Chuang, JAIR 2021). Drugs with fewer than 3 labs used a model trained on public NCBI results ({_e(ai.get('public', {}).get('labs') or '–')} labs). {ai.get('n_scored', 0):,} results scored, {ai.get('n_flagged', 0):,} flagged.</li>
{genome_line}
</ol>

<h2>4. Results</h2>
<table><tr><th>Check</th><th class="num">Results flagged</th><th class="num">Flags</th></tr>{checks}</table>

<h2>5. Which table each lab's letters follow</h2>
<p class="muted">Among results whose letter tells editions apart, the share each edition fits. Without test dates this shows which tables a lab follows, not whether it updated late.</p>
<table><tr><th>Lab</th><th>Standard</th><th class="num">Results that tell tables apart</th><th>Best-fitting editions</th><th class="num">Best fit</th><th class="num">Newest fits</th><th>Reading</th></tr>{labs}</table>

<h2>6. Limits</h2>
<ul>
<li>A flag means a letter disagrees with its MIC, the other labs or the genome. It does not say which value is wrong without further evidence; contact the lab before treating a flag as an error.</li>
<li>The learned check learns what most labs report; where most labs share a mistake, it learns it too.</li>
<li>Rules use only the breakpoint tables listed above. Results under a standard with no table were not checked by the rules.</li>
</ul>

<div class="sign"><div>Reviewed by (name, role)</div><div>Date</div></div>
</body></html>
"""
