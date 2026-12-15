"""Read isolate-by-drug lab records from the internal CSV format."""

import csv
import re
from dataclasses import dataclass
from pathlib import Path

from label_audit.mic import MIC, MICParseError, mic_from_parts, parse_mic

REQUIRED = ("record_id", "biosample", "bioproject", "organism", "drug", "letter")
OPTIONAL = ("standard", "standard_version", "test_year")
# A readable test_year is a whole year in this range.
TEST_YEAR_MIN, TEST_YEAR_MAX = 1900, 2100
KNOWN_STANDARDS = ("EUCAST", "CLSI")

_LETTERS = {
    "s": "S",
    "susceptible": "S",
    "i": "I",
    "intermediate": "I",
    "susceptible increased exposure": "I",
    "sdd": "I",
    "susceptible dose dependent": "I",
    "r": "R",
    "resistant": "R",
    "ns": "NS",
    "nonsusceptible": "NS",
    "non susceptible": "NS",
}
_SDD_KEYS = ("sdd", "susceptible dose dependent")


class RecordFileError(ValueError):
    """Raised when a records file is missing or malformed."""


@dataclass(frozen=True)
class Record:
    record_id: str
    biosample: str
    bioproject: str
    organism: str
    drug: str
    letter_raw: str
    letter: str | None
    mic_raw: str
    mic: MIC | None
    mic_error: str | None
    standard: str
    standard_version: str
    # The submitted letter was SDD. letter still holds I for it.
    sdd: bool = False
    # The optional test_year column as written, and the year when readable.
    test_year_raw: str = ""
    test_year: int | None = None

    @property
    def has_mic(self) -> bool:
        return self.mic_raw != ""

    @property
    def letter_not_defined(self) -> bool:
        return letter_not_defined(self.letter_raw)

    @property
    def test_year_unreadable(self) -> bool:
        return self.test_year_raw != "" and self.test_year is None


def _letter_key(text: str) -> str:
    return re.sub(r"[\s,\-_]+", " ", text.strip().lower()).strip()


def normalise_letter(text: str | None) -> str | None:
    """Return S, I, R or NS, or None when the letter cannot be checked."""
    if text is None:
        return None
    return _LETTERS.get(_letter_key(text))


def is_sdd_letter(text: str | None) -> bool:
    """Whether the lab reported the letter as susceptible-dose dependent."""
    return text is not None and _letter_key(text) in _SDD_KEYS


def letter_not_defined(text: str | None) -> bool:
    """Whether the lab reported the letter as "not defined"."""
    return text is not None and _letter_key(text) == "not defined"


def parse_test_year(text: str) -> int | None:
    """A four-digit year from 1900 to 2100, or None."""
    text = text.strip()
    if not re.fullmatch(r"\d{4}", text):
        return None
    year = int(text)
    return year if TEST_YEAR_MIN <= year <= TEST_YEAR_MAX else None


def normalise_standard(text: str) -> str:
    """Upper-case EUCAST and CLSI; leave anything else as written."""
    text = text.strip()
    return text.upper() if text.upper() in KNOWN_STANDARDS else text


def _mic(record: dict, single: bool) -> tuple[str, MIC | None, str | None]:
    if single:
        raw = record["mic"].strip()
        if raw == "":
            return raw, None, None
        try:
            return raw, parse_mic(raw), None
        except MICParseError as exc:
            return raw, None, str(exc)
    sign = record["mic_sign"].strip()
    value = record["mic_value"].strip()
    raw = f"{sign}{value}"
    if value == "":
        return raw, None, None if sign == "" else f"MIC sign {sign!r} has no value"
    try:
        return raw, mic_from_parts(sign, value), None
    except MICParseError as exc:
        return raw, None, str(exc)


def load_records(path: str | Path) -> list[Record]:
    """Load a records CSV.

    The MIC is either one column, mic, or two columns, mic_sign and
    mic_value. The standard, standard_version and test_year columns are
    optional.
    """
    path = Path(path)
    try:
        handle = path.open(newline="", encoding="utf-8")
    except OSError as exc:
        raise RecordFileError(f"{path}: cannot open: {exc.strerror}") from None

    with handle:
        reader = csv.DictReader(handle)
        header = reader.fieldnames
        if header is None:
            raise RecordFileError(f"{path}: file is empty")
        missing = [c for c in REQUIRED if c not in header]
        if missing:
            raise RecordFileError(f"{path}: missing columns: {', '.join(missing)}")
        single = "mic" in header
        split = "mic_sign" in header and "mic_value" in header
        if single and ("mic_sign" in header or "mic_value" in header):
            raise RecordFileError(
                f"{path}: use either mic or mic_sign plus mic_value, not both"
            )
        if not single and not split:
            raise RecordFileError(
                f"{path}: missing columns: mic, or mic_sign and mic_value"
            )

        records = []
        seen = {}
        for row in reader:
            where = f"{path}:{reader.line_num}"
            if None in row:
                raise RecordFileError(f"{where}: too many fields")
            if any(v is None for v in row.values()):
                raise RecordFileError(f"{where}: too few fields")
            record_id = row["record_id"].strip()
            if record_id == "":
                raise RecordFileError(f"{where}: record_id is empty")
            if record_id in seen:
                raise RecordFileError(
                    f"{where}: record_id {record_id!r} already used on line "
                    f"{seen[record_id]}"
                )
            seen[record_id] = reader.line_num
            mic_raw, mic, mic_error = _mic(row, single)
            letter_raw = row["letter"].strip()
            test_year_raw = (row.get("test_year") or "").strip()
            records.append(
                Record(
                    record_id=record_id,
                    biosample=row["biosample"].strip(),
                    bioproject=row["bioproject"].strip(),
                    organism=row["organism"].strip(),
                    drug=row["drug"].strip(),
                    letter_raw=letter_raw,
                    letter=normalise_letter(letter_raw),
                    mic_raw=mic_raw,
                    mic=mic,
                    mic_error=mic_error,
                    standard=normalise_standard(row.get("standard") or ""),
                    standard_version=(row.get("standard_version") or "").strip(),
                    sdd=is_sdd_letter(letter_raw),
                    test_year_raw=test_year_raw,
                    test_year=parse_test_year(test_year_raw),
                )
            )
    return records
