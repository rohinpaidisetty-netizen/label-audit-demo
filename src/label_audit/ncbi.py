"""Convert NCBI BioSample antibiogram rows into the records CSV."""

import csv
import json
import re
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

from label_audit import __version__
from label_audit.report import sha256

RECORD_COLUMNS = (
    "record_id",
    "biosample",
    "bioproject",
    "organism",
    "drug",
    "letter",
    "mic_sign",
    "mic_value",
    "standard",
    "standard_version",
)

REQUIRED = (
    "biosample",
    "bioproject",
    "organism",
    "antibiotic",
    "resistance phenotype",
    "measurement sign",
    "measurement",
    "measurement units",
    "laboratory typing method",
    "testing standard",
)

# NCBI's tokens for a value that was not supplied.
MISSING_TOKENS = frozenset(
    ("", "missing", "not determined", "not applicable", "not collected", "not provided")
)

DROP_REASONS = ("no measurement", "disk diffusion", "units mm", "units not mg/L")


class NCBIImportError(ValueError):
    """Raised when an NCBI antibiogram file or organism map is unusable."""


def header_key(name: str) -> str:
    """Lower-case a header and treat spaces and underscores alike."""
    return re.sub(r"[\s_]+", " ", name.strip().lower()).strip()


def _token(text: str) -> str:
    return re.sub(r"[\s_\-]+", " ", text.strip().lower()).strip()


def import_standard(text: str) -> str:
    """EUCAST or CLSI in upper case, blank for NCBI missing tokens, else as written."""
    text = text.strip()
    if text.upper() in ("EUCAST", "CLSI"):
        return text.upper()
    if _token(text) in MISSING_TOKENS:
        return ""
    return text


def drop_reason(row: dict) -> str | None:
    """Why a row is not an MIC record, or None to keep it."""
    if _token(row["measurement"]) in MISSING_TOKENS:
        return "no measurement"
    if _token(row["laboratory typing method"]) == "disk diffusion":
        return "disk diffusion"
    units = row["measurement units"].strip().lower()
    if units == "mm":
        return "units mm"
    if units != "mg/l":
        return "units not mg/L"
    return None


def _sniff_delimiter(path: Path) -> str:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        first = handle.readline()
    return "\t" if "\t" in first else ","


def next_record_id(biosample: str, drug: str, per_pair: Counter,
                   used: set[str]) -> str:
    """biosample|drug|n, where n counts the rows for that biosample and drug.

    Skips any id already used, and records the one returned in used.
    """
    while True:
        per_pair[(biosample, drug)] += 1
        record_id = f"{biosample}|{drug}|{per_pair[(biosample, drug)]}"
        if record_id not in used:
            used.add(record_id)
            return record_id


def load_organism_map(path: str | Path) -> dict[str, str]:
    """Read an organism,organism_group CSV, keyed by casefolded organism."""
    path = Path(path)
    try:
        handle = path.open(newline="", encoding="utf-8-sig")
    except OSError as exc:
        raise NCBIImportError(f"{path}: cannot open: {exc.strerror}") from None
    mapping: dict[str, str] = {}
    with handle:
        reader = csv.DictReader(handle)
        header = {header_key(h): h for h in reader.fieldnames or []}
        missing = [c for c in ("organism", "organism group") if c not in header]
        if missing:
            names = ", ".join(c.replace(" ", "_") for c in missing)
            raise NCBIImportError(f"{path}: missing columns: {names}")
        for row in reader:
            organism = (row[header["organism"]] or "").strip()
            group = (row[header["organism group"]] or "").strip()
            if organism == "":
                continue
            key = organism.casefold()
            if key in mapping and mapping[key] != group:
                raise NCBIImportError(
                    f"{path}:{reader.line_num}: organism {organism!r} is mapped "
                    f"to both {mapping[key]!r} and {group!r}"
                )
            mapping[key] = group
    return mapping


@dataclass
class ImportCounts:
    rows_read: int = 0
    rows_written: int = 0
    dropped: Counter = field(default_factory=Counter)
    standards_seen: Counter = field(default_factory=Counter)
    organisms_seen: Counter = field(default_factory=Counter)
    organisms_unmapped: Counter = field(default_factory=Counter)


def _rows(path: Path):
    try:
        handle = path.open(newline="", encoding="utf-8-sig")
    except OSError as exc:
        raise NCBIImportError(f"{path}: cannot open: {exc.strerror}") from None
    with handle:
        reader = csv.DictReader(handle, delimiter=_sniff_delimiter(path))
        if reader.fieldnames is None:
            raise NCBIImportError(f"{path}: file is empty")
        columns: dict[str, str] = {}
        for name in reader.fieldnames:
            columns.setdefault(header_key(name), name)
        missing = [c for c in REQUIRED if c not in columns]
        if missing:
            raise NCBIImportError(f"{path}: missing columns: {', '.join(missing)}")
        for row in reader:
            if None in row:
                raise NCBIImportError(f"{path}:{reader.line_num}: too many fields")
            yield {key: (row.get(name) or "") for key, name in columns.items()}


def import_ncbi(input_path: str | Path, out_path: str | Path,
                organism_map: str | Path | None = None) -> dict:
    """Write the records CSV and its import summary; return the summary."""
    input_path, out_path = Path(input_path), Path(out_path)
    mapping = load_organism_map(organism_map) if organism_map is not None else None
    counts = ImportCounts()
    out_rows = []
    used: set[str] = set()
    per_pair: Counter = Counter()

    for row in _rows(input_path):
        counts.rows_read += 1
        reason = drop_reason(row)
        if reason is not None:
            counts.dropped[reason] += 1
            continue
        biosample = row["biosample"].strip()
        drug = row["antibiotic"].strip().lower()
        organism = row["organism"].strip()
        counts.organisms_seen[organism] += 1
        counts.standards_seen[row["testing standard"].strip()] += 1
        if mapping is not None:
            group = mapping.get(organism.casefold())
            if group is None:
                counts.organisms_unmapped[organism] += 1
            else:
                organism = group
        record_id = next_record_id(biosample, drug, per_pair, used)
        out_rows.append(
            (
                record_id,
                biosample,
                row["bioproject"].strip(),
                organism,
                drug,
                row["resistance phenotype"].strip(),
                row["measurement sign"].strip(),
                row["measurement"].strip(),
                import_standard(row["testing standard"]),
                "",
            )
        )
    counts.rows_written = len(out_rows)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(RECORD_COLUMNS)
        writer.writerows(out_rows)

    summary = {
        "package_version": __version__,
        "input": {"path": str(input_path), "sha256": sha256(input_path)},
        "organism_map": (
            None
            if organism_map is None
            else {"path": str(organism_map), "sha256": sha256(organism_map)}
        ),
        "rows_read": counts.rows_read,
        "rows_written": counts.rows_written,
        "dropped": {r: counts.dropped[r] for r in DROP_REASONS},
        "standards_seen": dict(sorted(counts.standards_seen.items())),
        "organisms_seen": dict(sorted(counts.organisms_seen.items())),
    }
    if mapping is not None:
        summary["organisms_unmapped"] = dict(sorted(counts.organisms_unmapped.items()))
    summary_path(out_path).write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    return summary


def summary_path(out_path: str | Path) -> Path:
    """RECORDS.csv -> RECORDS.import_summary.json, next to it."""
    return Path(out_path).with_suffix(".import_summary.json")
