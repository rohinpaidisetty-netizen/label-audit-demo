"""import-mimic on synthetic tables in MIMIC-IV's hosp layout (no real data)."""

import csv
import gzip
import hashlib
import json
from pathlib import Path

import pytest

from label_audit.cli import main
from label_audit.mimic import (
    MIMICImportError,
    estimate_test_year,
    group_midpoint,
    import_mimic,
    mic_sign,
)
from label_audit.records import load_records

FIXTURES = Path(__file__).parent / "fixtures"
EVENTS = FIXTURES / "mimic_microbiologyevents_synthetic.csv"
PATIENTS = FIXTURES / "mimic_patients_synthetic.csv"
ORG_A = "Synthetic organism A (not real)"
GROUP_A = "Synthetic group A (not real)"


def _read(path):
    with Path(path).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _maps(tmp_path):
    organisms = tmp_path / "organisms.csv"
    organisms.write_text(f"organism,organism_group\n{ORG_A.lower()},{GROUP_A}\n",
                         encoding="utf-8")
    drugs = tmp_path / "drugs.csv"
    drugs.write_text("ab_name,drug\ntestdrug_a,testdrug_alpha\n", encoding="utf-8")
    return organisms, drugs


@pytest.mark.parametrize(
    "text, expected",
    [
        ("<=", "<="), ("=<", "<="), (">=", ">="), ("=>", ">="), ("=", "="),
        ("<", "<"), (">", ">"), (" < = ", "<="), ("<=        ", "<="),
        ("~", None), ("", None), ("==", None), ("<>", None),
    ],
)
def test_mic_sign(text, expected):
    assert mic_sign(text) == expected


def test_group_midpoint():
    assert group_midpoint("2011 - 2013") == 2012
    assert group_midpoint("2008-2010") == 2009
    assert group_midpoint("") is None
    assert group_midpoint("2011 - ") is None


@pytest.mark.parametrize(
    "chartdate, anchor_year, group, expected",
    [
        ("2150-03-04 00:00:00", "2150", "2011 - 2013", 2012),
        ("2153-07-01", "2150", "2011 - 2013", 2015),
        ("2179-11-30 00:00:00", "2180", "2017 - 2019", 2017),
        ("", "2150", "2011 - 2013", None),
        ("2150-03-04", "", "2011 - 2013", None),
        ("2150-03-04", "2150", "", None),
    ],
)
def test_estimate_test_year(chartdate, anchor_year, group, expected):
    assert estimate_test_year(chartdate, anchor_year, group) == expected


def test_rows_without_maps(tmp_path):
    out = tmp_path / "records.csv"
    import_mimic(EVENTS, PATIENTS, out)
    rows = _read(out)
    assert list(rows[0]) == [
        "record_id", "biosample", "bioproject", "organism", "drug", "letter",
        "mic_sign", "mic_value", "standard", "standard_version", "test_year",
    ]
    got = [
        (r["record_id"], r["organism"], r["letter"], r["mic_sign"], r["mic_value"],
         r["test_year"])
        for r in rows
    ]
    assert got == [
        ("90000001-70000001-1|testdrug_a|1", ORG_A, "S", "<=", "0.5", "2012"),
        ("90000001-70000001-2|testdrug_a|1", ORG_A, "R", ">=", "8", "2012"),
        ("90000001-70000002-1|testdrug_a|1", ORG_A.upper(), "I", "=", "2", "2015"),
        ("90000002-70000003-1|testdrug_b|1", "Synthetic organism B (not real)",
         "R", ">", "16", "2017"),
        ("90000003-70000004-1|testdrug_a|1", ORG_A, "S", "<", "0.25", ""),
        ("90000001-70000002-1|testdrug_a|2", ORG_A, "P", "<=", "1", "2015"),
    ]
    assert {r["bioproject"] for r in rows} == {"MIMIC-IV"}
    assert {r["standard"] for r in rows} == {"CLSI"}
    assert {r["standard_version"] for r in rows} == {""}
    assert rows[0]["biosample"] == "90000001-70000001-1"
    assert rows[3]["drug"] == "testdrug_b"


def test_summary_without_maps(tmp_path):
    out = tmp_path / "records.csv"
    summary = import_mimic(EVENTS, PATIENTS, out)
    assert json.loads((tmp_path / "records.import_summary.json").read_text()) == summary
    assert summary["package_version"] == "0.5.0"
    assert summary["inputs"]["microbiologyevents"]["sha256"] == _sha(EVENTS)
    assert summary["inputs"]["patients"]["sha256"] == _sha(PATIENTS)
    assert summary["organism_map"] is None and summary["drug_map"] is None
    assert summary["rows_read"] == 12
    assert summary["rows_without_ab_name"] == 1
    assert summary["rows_written"] == 6
    # Checked in order: row 7 lacks both dilution_value and interpretation.
    assert summary["dropped"] == {
        "no dilution_value": 2,
        "no interpretation": 1,
        "subject not in patients": 1,
        "unreadable comparison": 1,
    }
    assert summary["interpretations_seen"] == {"I": 1, "P": 1, "R": 2, "S": 2}
    assert summary["organisms_seen"] == {
        ORG_A.upper(): 1, ORG_A: 4, "Synthetic organism B (not real)": 1,
    }
    assert summary["drugs_seen"] == {"TESTDRUG_A": 4, "Testdrug_B": 1, "testdrug_a": 1}
    assert summary["test_year"] == {"min": 2012, "max": 2017, "blank": 1}
    assert "organisms_unmapped" not in summary
    assert "drugs_unmapped" not in summary


def test_maps_site_and_standard(tmp_path):
    organisms, drugs = _maps(tmp_path)
    out = tmp_path / "records.csv"
    summary = import_mimic(EVENTS, PATIENTS, out, organisms, drugs,
                           site="SITE-FAKE", standard="EUCAST")
    rows = _read(out)
    assert [r["organism"] for r in rows] == [GROUP_A] * 3 + [
        "Synthetic organism B (not real)", GROUP_A, GROUP_A,
    ]
    assert [r["drug"] for r in rows] == [
        "testdrug_alpha", "testdrug_alpha", "testdrug_alpha", "testdrug_b",
        "testdrug_alpha", "testdrug_alpha",
    ]
    assert rows[0]["record_id"] == "90000001-70000001-1|testdrug_alpha|1"
    assert {r["bioproject"] for r in rows} == {"SITE-FAKE"}
    assert {r["standard"] for r in rows} == {"EUCAST"}
    assert summary["organism_map"]["sha256"] == _sha(organisms)
    assert summary["drug_map"]["sha256"] == _sha(drugs)
    assert summary["organisms_unmapped"] == {"Synthetic organism B (not real)": 1}
    assert summary["drugs_unmapped"] == {"Testdrug_B": 1}


def test_gzip_inputs(tmp_path):
    events = tmp_path / "microbiologyevents.csv.gz"
    patients = tmp_path / "patients.csv.gz"
    events.write_bytes(gzip.compress(EVENTS.read_bytes()))
    patients.write_bytes(gzip.compress(PATIENTS.read_bytes()))
    import_mimic(EVENTS, PATIENTS, tmp_path / "plain.csv")
    summary = import_mimic(events, patients, tmp_path / "gz.csv")
    assert (tmp_path / "gz.csv").read_bytes() == (tmp_path / "plain.csv").read_bytes()
    assert summary["inputs"]["microbiologyevents"]["sha256"] == _sha(events)


def test_output_loads_as_records(tmp_path):
    out = tmp_path / "records.csv"
    import_mimic(EVENTS, PATIENTS, out)
    records = load_records(out)
    assert [r.test_year for r in records] == [2012, 2012, 2015, 2017, None, 2015]
    assert records[-1].letter is None


def test_errors(tmp_path):
    bad = tmp_path / "patients.csv"
    bad.write_text("subject_id,anchor_year\n1,2150\n", encoding="utf-8")
    with pytest.raises(MIMICImportError, match="missing columns: anchor_year_group"):
        import_mimic(EVENTS, bad, tmp_path / "o.csv")
    twice = tmp_path / "twice.csv"
    twice.write_text(
        "subject_id,anchor_year,anchor_year_group\n1,2150,2011 - 2013\n"
        "1,2151,2011 - 2013\n", encoding="utf-8",
    )
    with pytest.raises(MIMICImportError, match="two different anchor years"):
        import_mimic(EVENTS, twice, tmp_path / "o.csv")
    drugs = tmp_path / "drugs.csv"
    drugs.write_text("ab_name,drug\nX,a\nx,b\n", encoding="utf-8")
    with pytest.raises(MIMICImportError, match="mapped to both"):
        import_mimic(EVENTS, PATIENTS, tmp_path / "o.csv", drug_map=drugs)
    with pytest.raises(MIMICImportError, match="cannot open"):
        import_mimic(tmp_path / "missing.csv", PATIENTS, tmp_path / "o.csv")


def test_cli(tmp_path, capsys):
    organisms, drugs = _maps(tmp_path)
    out = tmp_path / "records.csv"
    code = main(["import-mimic", str(EVENTS), str(PATIENTS), "--out", str(out),
                 "--organism-map", str(organisms), "--drug-map", str(drugs),
                 "--site", "SITE-FAKE"])
    assert code == 0
    line = capsys.readouterr().out
    assert ("12 rows read, 1 without ab_name, 6 records written, 5 rows dropped, "
            "1 organisms not in the map, 1 drugs not in the map") in line
    assert main(["import-mimic", str(EVENTS), str(tmp_path / "nope.csv"),
                 "--out", str(out)]) == 2
    assert "cannot open" in capsys.readouterr().err
