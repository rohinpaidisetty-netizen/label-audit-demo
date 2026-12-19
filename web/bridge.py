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
from label_audit.ncbi import NCBIImportError, import_ncbi
from label_audit.records import REQUIRED, load_records
from label_audit.report import git_commit, write_outputs

import adjudication
import genome
import impact
import learned

# Flag rows sent to the page. All of them are still in flags.csv.
MAX_FLAG_ROWS = 3000
MAX_LABS = 40
MAX_DRUGS = 16
_VALID_FROM = re.compile(r"valid from (\d{4}-\d{2}-\d{2})")
LETTER_WORDS = {"S": "susceptible", "I": "intermediate", "R": "resistant",
                "NS": "non-susceptible"}

# State kept between analyse() and explain().
_state: dict = {}
_public_cache: dict = {}


def _commit() -> str | None:
    try:
        return git_commit()
    except Exception:          # no git in the browser; the stamped file is enough
        return None


def _public(path: str | None) -> dict:
    """The public model, loaded once."""
    if not path or not Path(path).exists():
        return {}
    if path not in _public_cache:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        _public_cache[path] = {"models": learned.load_public(data), "source": data.get("source", {})}
    return _public_cache[path]


class FileFormatError(ValueError):
    """The uploaded file is neither an NCBI antibiogram table nor a label-audit records file."""


def _header_names(path: str | Path) -> set:
    with Path(path).open(encoding="utf-8-sig", errors="replace") as handle:
        header = handle.readline()
    return {n.strip().strip('"').lower() for n in re.split(r"[,\t]", header)}


def format_error(shown: str, path: str | Path) -> FileFormatError:
    """Say in plain words why a file can't be read, naming what a records file needs."""
    names = _header_names(path)
    needed = list(REQUIRED)
    if not ({"mic"} <= names or {"mic_sign", "mic_value"} <= names):
        needed.append("mic")
    missing = [c for c in needed if c not in names]
    text = (f"{shown} isn't an NCBI antibiogram table or a label-audit records file, so nothing was checked. "
            "A records file needs the columns record_id, biosample, bioproject, organism, drug, letter and mic.")
    if len(missing) < len(needed):          # it looks like a records file with columns missing
        listed = missing[0] if len(missing) == 1 else f"{', '.join(missing[:-1])} and {missing[-1]}"
        text += f" This one is missing {listed}."
    return FileFormatError(text + " The README describes both formats.")


def detect_format(path: str | Path) -> str:
    """'records' for label-audit's own CSV, else 'ncbi' for an NCBI export."""
    names = _header_names(path)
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


def _write_labels(path: Path, records, flags, table: Table, ai_scores: dict,
                  gene_conflicts: set) -> None:
    """Each record with the letter its MIC implies, the AI's view and its flags."""
    codes = defaultdict(list)
    for f in flags:
        if f.check not in codes[f.record_id]:
            codes[f.record_id].append(f.check)
    for rid in gene_conflicts:
        codes[rid].append(genome.CODE)
    for rid, sc in ai_scores.items():
        if sc["flag"]:
            codes[rid].append(learned.CODE)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["record_id", "biosample", "bioproject", "organism", "drug",
                         "submitted_letter", "mic", "standard_recorded",
                         "edition_used", "implied_letter", "status", "ai_letter",
                         "ai_p_submitted", "flags"])
        for rec in records:
            edition, implied = "", ""
            if checkable(rec, table):
                row, letter = swap.implied_for(rec, table)
                if row is not None:
                    edition = f"{row.standard} {row.version}"
                    implied = letter or "uncertain"
            sc = ai_scores.get(rec.record_id)
            writer.writerow([rec.record_id, rec.biosample, rec.bioproject,
                             rec.organism, rec.drug, rec.letter_raw, rec.mic_raw,
                             rec.standard, edition, implied, status(rec, table),
                             sc["ai_letter"] if sc else "",
                             f"{sc['p_given']:.4f}" if sc else "",
                             ";".join(codes[rec.record_id])])


def _ai_reason(rec, sc, res) -> str:
    cv = learned.scorer(res, rec)
    who = (f"a model trained on public NCBI results from {cv['trained_labs']} labs"
           if cv and cv["source"] == "public" else
           f"a model trained on {cv['trained_on']:,} results from {cv['trained_labs']} other labs"
           if cv else "the model")
    return (f"For MIC {rec.mic_raw!r}, {who} gives {rec.letter_raw!r} a "
            f"{100 * sc['p_given']:.0f}% chance and expects {sc['ai_letter']}")


def _ai_summary(records, res, rule_flags, table: Table, public: dict) -> dict:
    scores = res["scores"]
    by_std = Counter()
    for g in res["groups"].values():
        for r in g.records:
            if r.record_id in scores:
                by_std[g.standard] += 1
    both = rules_only = ai_only = neither = 0
    for r in records:
        if r.record_id not in scores or not checkable(r, table):
            continue
        a, b = scores[r.record_id]["flag"], r.record_id in rule_flags
        both += a and b
        rules_only += b and not a
        ai_only += a and not b
        neither += not a and not b
    src = public.get("source", {}) if public else {}
    return {
        "n_scored": len(scores),
        "n_flagged": sum(1 for s in scores.values() if s["flag"]),
        "scored_by_standard": dict(by_std),
        "agreement": {"both": both, "rules_only": rules_only, "ai_only": ai_only,
                      "neither": neither},
        "groups": learned.group_rows(res, table)[:60],
        "public": {"labs": src.get("labs"), "records": src.get("records"),
                   "models": len(public.get("models", {})) if public else 0},
    }


def _genome(records, table: Table, genotypes_path: str | None):
    """Genome view per record, or None without a genotype file."""
    if not genotypes_path or not Path(genotypes_path).exists():
        return None
    genotypes = genome.load(genotypes_path)
    implied = {}
    for rec in records:
        if checkable(rec, table):
            row, letter = swap.implied_for(rec, table)
            if row is not None and letter:
                implied[rec.record_id] = letter
    return genome.audit(records, genotypes, implied)


def _gene_reason(rec, view) -> str:
    genes = ", ".join(view["genes"])
    these = "These usually make" if len(view["genes"]) > 1 else "This usually makes"
    text = (f"{genes} found. {these} {rec.drug} fail, "
            f"but the letter is {rec.letter_raw!r}")
    if view["verdict"] == "supports_mic":
        text += ". The MIC agrees with the gene, so the letter is the likely error"
    return text


def analyse(input_path: str, breakpoints_path: str, out_dir: str,
            blank_standard: str = "eucast", public_model_path: str | None = None,
            genotypes_path: str | None = None, user_breakpoints_path: str | None = None,
            names: dict | None = None) -> str:
    """Run every check on one uploaded file. Returns JSON for the page.

    names holds the original file names for the report: input, genotypes,
    table.
    """
    if isinstance(names, str):          # the page passes JSON
        names = json.loads(names)
    names = names or {}
    input_path, out = Path(input_path), Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    base_table = Path(breakpoints_path)
    custom = None
    if user_breakpoints_path and Path(user_breakpoints_path).exists():
        combined = out.parent / "breakpoints_combined.csv"
        custom = adjudication.merge_tables(base_table, Path(user_breakpoints_path), combined)
        custom["name"] = names.get("table", Path(user_breakpoints_path).name)
        breakpoints_path = str(combined)
    fmt = detect_format(input_path)
    import_summary = None
    records_path = input_path
    if fmt == "ncbi":
        records_path = out / "records.csv"
        try:
            import_summary = import_ncbi(input_path, records_path)
        except NCBIImportError as exc:
            if "missing columns" not in str(exc):
                raise
            raise format_error(names.get("input") or input_path.name, input_path) from None

    table = Table(load_breakpoints(breakpoints_path), blank_standard, "as-i")
    records = load_records(records_path)
    result = run_all(records, table)
    write_outputs(out, result, records_path, Path(breakpoints_path), table)
    public = _public(public_model_path)
    ai = learned.audit(records, public=public.get("models"))
    gen = _genome(records, table, genotypes_path)
    gene_conflicts = {rid for rid, v in gen["per"].items() if v["conflict"]} if gen else set()
    _write_labels(out / "labels_checked.csv", records, result.flags, table, ai["scores"],
                  gene_conflicts)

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

    # Genome conflicts, then the learned check's flags, after the rule flags.
    gene_rows = []
    for rec in records:
        view = gen["per"].get(rec.record_id) if gen else None
        if view and view["conflict"]:
            gene_rows.append({
                "record_id": rec.record_id, "biosample": rec.biosample,
                "organism": rec.organism, "bioproject": rec.bioproject,
                "drug": rec.drug, "check": genome.CODE, "level": "genome",
                "submitted": rec.letter_raw, "mic": rec.mic_raw,
                "implied": "R", "reason": _gene_reason(rec, view),
            })
    room = max(0, MAX_FLAG_ROWS - len(flags))
    flags.extend(gene_rows[:room])

    ai_rows = []
    for rec in records:
        sc = ai["scores"].get(rec.record_id)
        if sc and sc["flag"]:
            ai_rows.append({
                "record_id": rec.record_id, "biosample": rec.biosample,
                "organism": rec.organism, "bioproject": rec.bioproject,
                "drug": rec.drug, "check": learned.CODE, "level": "ai",
                "submitted": rec.letter_raw, "mic": rec.mic_raw,
                "implied": sc["ai_letter"], "reason": _ai_reason(rec, sc, ai),
            })
    with (out / "ai_flags.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["record_id", "bioproject", "drug", "submitted_letter", "mic",
                         "ai_letter", "reason"])
        for row in ai_rows:
            writer.writerow([row["record_id"], row["bioproject"], row["drug"],
                             row["submitted"], row["mic"], row["implied"], row["reason"]])
    room = max(0, MAX_FLAG_ROWS - len(flags))
    flags.extend(ai_rows[:room])

    rule_flags = {f.record_id for f in result.flags if f.level == "flag"}
    codes = defaultdict(list)
    for f in result.flags:
        if f.check not in codes[f.record_id]:
            codes[f.record_id].append(f.check)
    for row in gene_rows:
        codes[row["record_id"]].append(genome.CODE)
    for row in ai_rows:
        codes[row["record_id"]].append(learned.CODE)
    flagged_any = {f.record_id for f in result.flags}
    lab_eds = adjudication.lab_editions(records, table)
    _state.clear()
    _state.update(records=by_id, table=table, flagged_ids=flagged_any, ai=ai,
                  public=public, codes=dict(codes), out=out, genome=gen)

    data = {
        "input_format": fmt,
        "import_summary": import_summary,
        "n_records": result.n_records,
        "n_flag_rows": len(result.flags),
        "n_records_flagged": result.n_records_flagged,
        "n_checkable": result.status_counts.get("checkable", 0),
        "status_counts": dict(result.status_counts),
        "checks": [{"code": c, "rows": check_rows.get(c, 0),
                    "records": check_records[c]} for c in CHECK_CODES]
        + [{"code": genome.CODE, "rows": len(gene_rows), "records": len(gene_rows)}]
        + [{"code": learned.CODE, "rows": len(ai_rows), "records": len(ai_rows)}],
        "genome": gen["summary"] if gen else None,
        "ai": _ai_summary(records, ai, rule_flags, table, public),
        "impact": {
            "antibiogram": impact.antibiogram(records, table, flagged_any),
            "simulator": impact.simulator(records, table),
            "versions": impact.eucast_versions(table),
            "min_isolates": impact.MIN_ISOLATES,
        },
        "labs": _labs(records, result.flags),
        "n_labs": len({r.bioproject for r in records}),
        "n_labs_flagged": len({f.bioproject for f in result.flags}),
        "flags": flags,
        "flags_truncated": len(result.flags) + len(gene_rows) + len(ai_rows) > len(flags),
        "swaps": _swaps(result.summaries),
        "time_machine": _time_machine(records, table),
        "lab_editions": lab_eds[:60],
        "custom_table": custom,
    }
    eucast_versions = [v["version"] for v in impact.eucast_versions(table)]
    tables = [{"name": "EUCAST Clinical Breakpoint Tables (bundled)", "standards": ["EUCAST"],
               "versions": f"{eucast_versions[0]} to {eucast_versions[-1]}" if eucast_versions else "–",
               "sha256": adjudication.sha256(base_table)}]
    if custom:
        tables.append({"name": custom["name"], "standards": custom["standards"],
                       "versions": "; ".join(f"{s}: {', '.join(v)}" for s, v in custom["versions"].items()),
                       "sha256": custom["sha256"]})
    report = adjudication.report_html({
        "data": data, "tables": tables, "lab_editions": lab_eds,
        "checks": [{"name": adjudication.CHECK_NAMES.get(c["code"], c["code"]),
                    "records": c["records"], "rows": c["rows"]} for c in data["checks"]],
        "commit": _commit(),
        "input_name": names.get("input", input_path.name),
        "input_sha": adjudication.sha256(input_path),
        "blank_standard": blank_standard,
        "genotypes_name": names.get("genotypes", "genotype file"),
        "genotypes_sha": adjudication.sha256(genotypes_path) if gen else "",
    })
    (out / "adjudication_report.html").write_text(report, encoding="utf-8")
    data["downloads"] = sorted(p.name for p in out.iterdir() if p.is_file())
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
    ai_res = _state.get("ai")
    sc = ai_res["scores"].get(record_id) if ai_res else None
    ai_view = None
    if sc:
        ai_view = {"p_given": sc["p_given"], "ai_letter": sc["ai_letter"],
                   "flag": sc["flag"], "probs": sc["probs"], "curve": learned.curve(ai_res, rec)}
    gen = _state.get("genome")
    gene_view = gen["per"].get(record_id) if gen else None
    return json.dumps({
        "ai": ai_view,
        "genome": gene_view,
        "has_genotypes": gen is not None,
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


# ---------------------------------------------------------------------------
# Stress test: plant known errors in the clean part of a file and count how
# many label-audit catches. Synthetic by design; it measures the checker,
# not the labs.

_WORD = {"S": "susceptible", "I": "intermediate", "R": "resistant"}
_FLIP = {"S": "R", "R": "S", "I": "R"}
PLANTED_TYPES = ("typo", "old_table", "swapped_lab")


def _wilson(k: int, n: int, z: float = 1.96) -> list[float | None]:
    """95% Wilson interval for k successes out of n."""
    if n == 0:
        return [None, None]
    p = k / n
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return [max(0.0, mid - half), min(1.0, mid + half)]


def _clean_base(records, table: Table, flagged_ids: set) -> list:
    """Checkable, unflagged records whose letter already matches its MIC."""
    base = []
    for rec in records:
        if rec.record_id in flagged_ids or not checkable(rec, table):
            continue
        row, implied = swap.implied_for(rec, table)
        if row is None or implied not in _WORD or rec.letter != implied:
            continue
        base.append((rec, row, implied))
    return base


def _older_letter(rec, table: Table, implied: str) -> str | None:
    """A letter an older edition gives this MIC that the newest does not."""
    rows = table.editions(effective_standard(rec, table), rec.drug, rec.organism)
    for row in rows[:-1]:
        cat = interpret(rec.mic, row).category
        if cat in _WORD and cat != implied:
            return cat
    return None


def stress_test(rate: float = 0.1, seed: int = 1) -> str:
    """Plant three kinds of error and report how many each check catches."""
    import random

    records = list(_state["records"].values())
    table: Table = _state["table"]
    flagged_ids = _state.get("flagged_ids", set())
    rng = random.Random(seed)
    base = _clean_base(records, table, flagged_ids)
    planted: dict[str, str] = {}
    letters: dict[str, str] = {}

    # One lab and drug with at least 20 clean S/R results gets S and R reversed.
    groups = defaultdict(list)
    for rec, row, implied in base:
        if implied in ("S", "R"):
            groups[(rec.bioproject, rec.drug)].append(rec)
    big = [g for g in groups.values() if len(g) >= swap.SWAP_MIN_N]
    if big:
        lab = rng.choice(big)
        for rec in lab:
            planted[rec.record_id] = "swapped_lab"
            letters[rec.record_id] = _FLIP[rec.letter]

    # Single records: a letter from an old table, or a typo-like wrong letter.
    rest = [(r, row, i) for r, row, i in base if r.record_id not in planted]
    rng.shuffle(rest)
    n_each = max(1, int(len(rest) * rate / 2)) if rest else 0
    for rec, row, implied in rest:
        if sum(t == "old_table" for t in planted.values()) >= n_each:
            break
        old = _older_letter(rec, table, implied)
        if old:
            planted[rec.record_id] = "old_table"
            letters[rec.record_id] = old
    typos = 0
    for rec, row, implied in rest:
        if typos >= n_each:
            break
        if rec.record_id in planted:
            continue
        planted[rec.record_id] = "typo"
        letters[rec.record_id] = rng.choice([c for c in "SIR" if c != implied])
        typos += 1

    base_ids = {rec.record_id for rec, _, _ in base}
    mutated = []
    for rec in records:
        if rec.record_id not in base_ids:
            continue
        if rec.record_id in letters:
            new = letters[rec.record_id]
            rec = replace(rec, letter_raw=_WORD[new], letter=new, sdd=False)
        mutated.append(rec)

    result = run_all(mutated, table)
    caught = defaultdict(set)
    for f in result.flags:
        caught[f.record_id].add(f.check)
    public = _state.get("public") or {}
    ai = learned.audit(mutated, seed=seed, public=public.get("models"))
    ai_hit = {rid for rid, sc in ai["scores"].items() if sc["flag"]}

    rows = []
    for kind in PLANTED_TYPES:
        ids = [i for i, t in planted.items() if t == kind]
        hit = [i for i in ids if caught.get(i)]
        by_check = Counter(c for i in hit for c in caught[i])
        ai_n = sum(1 for i in ids if i in ai_hit)
        rows.append({
            "kind": kind,
            "planted": len(ids),
            "caught": len(hit),
            "ci": _wilson(len(hit), len(ids)),
            "checks": dict(by_check),
            "ai_caught": ai_n,
            "ai_ci": _wilson(ai_n, len(ids)),
        })
    clean_ids = [rec.record_id for rec in mutated if rec.record_id not in planted]
    false_flags = sum(1 for i in clean_ids if caught.get(i))
    ai_false = sum(1 for i in clean_ids if i in ai_hit)
    return json.dumps({
        "n_base": len(base),
        "rate": rate,
        "seed": seed,
        "rows": rows,
        "n_clean": len(clean_ids),
        "false_flags": false_flags,
        "false_ci": _wilson(false_flags, len(clean_ids)),
        "ai_false_flags": ai_false,
        "ai_false_ci": _wilson(ai_false, len(clean_ids)),
        "ai_scored": len(ai["scores"]),
        # The lab is picked at random and not named: its real letters were fine.
        "swapped_lab": None if not big else {"drug": lab[0].drug, "n": len(lab)},
    }, allow_nan=False)


def harmonize(version: str, other_standards: bool = False) -> str:
    """Write harmonized_EUCAST_<version>.csv for the last file analysed."""
    records = list(_state["records"].values())
    name = f"harmonized_EUCAST_{version}.csv"
    counts = impact.harmonize(records, _state["table"], version, _state["out"] / name,
                              bool(other_standards), _state["codes"])
    return json.dumps({"name": name, **counts})
