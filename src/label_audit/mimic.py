"""Convert MIMIC-IV hosp microbiologyevents rows into the records CSV.

label-audit ships no MIMIC data. Users get MIMIC-IV from PhysioNet under
its license.
"""

import csv
import gzip
import io
import json
import re
from collections import Counter
from pathlib import Path

from label_audit import __version__
from label_audit.ncbi import (
    RECORD_COLUMNS as NCBI_RECORD_COLUMNS,
    NCBIImportError,
    header_key,
    load_organism_map,
    next_record_id,
    summary_path,
)
from label_audit.report import sha256

RECORD_COLUMNS = NCBI_RECORD_COLUMNS + ("test_year",)

EVENT_COLUMNS = (
    "subject_id",
    "micro_specimen_id",
    "chartdate",
    "org_name",
    "isolate_num",
    "ab_name",
    "dilution_comparison",
    "dilution_value",
    "interpretation",
)
PATIENT_COLUMNS = ("subject_id", "anchor_year", "anchor_year_group")

DROP_REASONS = (
    "no dilution_value",
    "no interpretation",
    "subject not in patients",
    "unreadable comparison",
)

SIGNS = {"<=": "<=", "=<": "<=", ">=": ">=", "=>": ">=", "=": "=", "<": "<", ">": ">"}
STANDARDS = ("CLSI", "EUCAST")
DEFAULT_SITE = "MIMIC-IV"


class MIMICImportError(ValueError):
    """Raised when a MIMIC table or a map is unusable."""


def mic_sign(comparison: str) -> str | None:
    """The records mic_sign for a dilution_comparison, or None if unreadable."""
    return SIGNS.get(re.sub(r"\s+", "", comparison))


def group_midpoint(group: str) -> int | None:
    """The middle year of an anchor_year_group such as "2011 - 2013"."""
    match = re.fullmatch(r"\s*(\d{4})\s*-\s*(\d{4})\s*", group)
    if match is None:
        return None
    low, high = int(match[1]), int(match[2])
    return (low + high) // 2


def estimate_test_year(chartdate: str, anchor_year: str,
                       anchor_year_group: str) -> int | None:
    """Estimate the real year of a shifted chartdate.

    midpoint(anchor_year_group) + (year(chartdate) - anchor_year). MIMIC only
    says the anchor year falls somewhere in the group, so the result is
    approximate, about plus or minus 1 year. None if any part is unreadable.
    """
    date = re.match(r"\s*(\d{4})", chartdate)
    midpoint = group_midpoint(anchor_year_group)
    anchor = anchor_year.strip()
    if date is None or midpoint is None or not re.fullmatch(r"\d{4}", anchor):
        return None
    return midpoint + (int(date[1]) - int(anchor))


def _open_text(path: Path):
    try:
        with path.open("rb") as raw:
            magic = raw.read(2)
        if magic == b"\x1f\x8b":
            return io.TextIOWrapper(
                gzip.open(path, "rb"), encoding="utf-8-sig", newline=""
            )
        return path.open(newline="", encoding="utf-8-sig")
    except OSError as exc:
        raise MIMICImportError(f"{path}: cannot open: {exc.strerror}") from None


def _rows(path: Path, required: tuple[str, ...]):
    handle = _open_text(path)
    with handle:
        try:
            reader = csv.DictReader(handle)
            if reader.fieldnames is None:
                raise MIMICImportError(f"{path}: file is empty")
            columns: dict[str, str] = {}
            for name in reader.fieldnames:
                columns.setdefault(header_key(name), name)
            missing = [c for c in required if header_key(c) not in columns]
            if missing:
                raise MIMICImportError(f"{path}: missing columns: {', '.join(missing)}")
            for row in reader:
                if None in row:
                    raise MIMICImportError(f"{path}:{reader.line_num}: too many fields")
                yield {c: (row.get(columns[header_key(c)]) or "") for c in required}
        except (OSError, EOFError, gzip.BadGzipFile) as exc:
            raise MIMICImportError(f"{path}: cannot read: {exc}") from None


def load_patients(path: str | Path) -> dict[str, tuple[str, str]]:
    """subject_id -> (anchor_year, anchor_year_group)."""
    path = Path(path)
    patients: dict[str, tuple[str, str]] = {}
    for row in _rows(path, PATIENT_COLUMNS):
        subject = row["subject_id"].strip()
        if subject == "":
            continue
        anchors = (row["anchor_year"].strip(), row["anchor_year_group"].strip())
        if subject in patients and patients[subject] != anchors:
            raise MIMICImportError(
                f"{path}: subject_id {subject!r} has two different anchor years"
            )
        patients[subject] = anchors
    return patients


def load_drug_map(path: str | Path) -> dict[str, str]:
    """Read an ab_name,drug CSV, keyed by casefolded ab_name."""
    path = Path(path)
    try:
        handle = path.open(newline="", encoding="utf-8-sig")
    except OSError as exc:
        raise MIMICImportError(f"{path}: cannot open: {exc.strerror}") from None
    mapping: dict[str, str] = {}
    with handle:
        reader = csv.DictReader(handle)
        header = {header_key(h): h for h in reader.fieldnames or []}
        missing = [c for c in ("ab name", "drug") if c not in header]
        if missing:
            names = ", ".join(c.replace(" ", "_") for c in missing)
            raise MIMICImportError(f"{path}: missing columns: {names}")
        for row in reader:
            ab_name = (row[header["ab name"]] or "").strip()
            drug = (row[header["drug"]] or "").strip()
            if ab_name == "":
                continue
            key = ab_name.casefold()
            if key in mapping and mapping[key] != drug:
                raise MIMICImportError(
                    f"{path}:{reader.line_num}: ab_name {ab_name!r} is mapped "
                    f"to both {mapping[key]!r} and {drug!r}"
                )
            mapping[key] = drug
    return mapping


def drop_reason(row: dict, patients: dict) -> str | None:
    """Why a row with an ab_name is not written, or None to keep it."""
    if row["dilution_value"].strip() == "":
        return "no dilution_value"
    if row["interpretation"].strip() == "":
        return "no interpretation"
    if row["subject_id"].strip() not in patients:
        return "subject not in patients"
    if mic_sign(row["dilution_comparison"]) is None:
        return "unreadable comparison"
    return None


def _file(path) -> dict:
    return {"path": str(path), "sha256": sha256(path)}


def import_mimic(events_path: str | Path, patients_path: str | Path,
                 out_path: str | Path, organism_map: str | Path | None = None,
                 drug_map: str | Path | None = None, site: str = DEFAULT_SITE,
                 standard: str = "CLSI") -> dict:
    """Write the records CSV and its import summary; return the summary."""
    if standard not in STANDARDS:
        raise MIMICImportError(f"standard must be CLSI or EUCAST, got {standard!r}")
    events_path, patients_path = Path(events_path), Path(patients_path)
    out_path = Path(out_path)
    try:
        organisms = None if organism_map is None else load_organism_map(organism_map)
    except NCBIImportError as exc:
        raise MIMICImportError(str(exc)) from None
    drugs = None if drug_map is None else load_drug_map(drug_map)
    patients = load_patients(patients_path)

    rows_read = rows_without_ab_name = 0
    dropped: Counter = Counter()
    interpretations: Counter = Counter()
    organisms_seen: Counter = Counter()
    organisms_unmapped: Counter = Counter()
    drugs_seen: Counter = Counter()
    drugs_unmapped: Counter = Counter()
    years: list[int] = []
    test_year_blank = 0
    out_rows = []
    used: set[str] = set()
    per_pair: Counter = Counter()

    for row in _rows(events_path, EVENT_COLUMNS):
        rows_read += 1
        ab_name = row["ab_name"].strip()
        if ab_name == "":
            rows_without_ab_name += 1
            continue
        reason = drop_reason(row, patients)
        if reason is not None:
            dropped[reason] += 1
            continue

        subject = row["subject_id"].strip()
        organism = row["org_name"].strip()
        organisms_seen[organism] += 1
        if organisms is not None:
            group = organisms.get(organism.casefold())
            if group is None:
                organisms_unmapped[organism] += 1
            else:
                organism = group
        drugs_seen[ab_name] += 1
        drug = None if drugs is None else drugs.get(ab_name.casefold())
        if drug is None:
            if drugs is not None:
                drugs_unmapped[ab_name] += 1
            drug = ab_name.lower()

        letter = row["interpretation"].strip()
        interpretations[letter] += 1
        anchor_year, anchor_group = patients[subject]
        year = estimate_test_year(row["chartdate"], anchor_year, anchor_group)
        if year is None:
            test_year_blank += 1
        else:
            years.append(year)

        biosample = (
            f"{subject}-{row['micro_specimen_id'].strip()}-"
            f"{row['isolate_num'].strip()}"
        )
        record_id = next_record_id(biosample, drug, per_pair, used)
        out_rows.append(
            (
                record_id,
                biosample,
                site,
                organism,
                drug,
                letter,
                mic_sign(row["dilution_comparison"]),
                row["dilution_value"].strip(),
                standard,
                "",
                "" if year is None else str(year),
            )
        )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(RECORD_COLUMNS)
        writer.writerows(out_rows)

    summary = {
        "package_version": __version__,
        "inputs": {
            "microbiologyevents": _file(events_path),
            "patients": _file(patients_path),
        },
        "organism_map": None if organism_map is None else _file(organism_map),
        "drug_map": None if drug_map is None else _file(drug_map),
        "site": site,
        "standard": standard,
        "rows_read": rows_read,
        "rows_without_ab_name": rows_without_ab_name,
        "rows_written": len(out_rows),
        "dropped": {r: dropped[r] for r in DROP_REASONS},
        "interpretations_seen": dict(sorted(interpretations.items())),
        "organisms_seen": dict(sorted(organisms_seen.items())),
        "drugs_seen": dict(sorted(drugs_seen.items())),
        "test_year": {
            "min": min(years) if years else None,
            "max": max(years) if years else None,
            "blank": test_year_blank,
        },
    }
    if organisms is not None:
        summary["organisms_unmapped"] = dict(sorted(organisms_unmapped.items()))
    if drugs is not None:
        summary["drugs_unmapped"] = dict(sorted(drugs_unmapped.items()))
    summary_path(out_path).write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    return summary
