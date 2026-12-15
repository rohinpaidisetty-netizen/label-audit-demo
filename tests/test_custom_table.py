"""A customer's own breakpoint table, lab table currency and the report.

Every CLSI row here is synthetic: a made-up drug and organism, never real
CLSI values.
"""

import csv
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
WEB = ROOT / "web"
sys.path.insert(0, str(WEB))

import adjudication  # noqa: E402
import bridge  # noqa: E402

ORG = "Synthetic group A (not real)"
USER_TABLE = [
    ("CLSI", "synthetic-2020", ORG, "notrealmycin", "2", "", "8"),
    ("CLSI", "synthetic-2021", ORG, "notrealmycin", "0.5", "", "2"),
]


def _write_table(path, rows):
    with path.open("w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(adjudication.COLUMNS)
        for r in rows:
            w.writerow(list(r) + ["synthetic test values - not real"])


def _write_records(path):
    rows = []
    # Lab Old reads MIC 1 as S: only the 2020 table allows that.
    for i in range(8):
        rows.append((f"OLD-{i}", "Lab Old", "1", "susceptible"))
    # Lab New reads MIC 1 as I: only the 2021 table allows that.
    for i in range(8):
        rows.append((f"NEW-{i}", "Lab New", "1", "intermediate"))
    # Lab Bad calls MIC 16 S: no table allows that.
    for i in range(6):
        rows.append((f"BAD-{i}", "Lab Bad", "16", "susceptible"))
    with path.open("w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(["record_id", "biosample", "bioproject", "organism", "drug", "letter",
                    "mic", "standard", "standard_version"])
        for bs, lab, mic, letter in rows:
            w.writerow([f"{bs}|notrealmycin|1", bs, lab, ORG, "notrealmycin", letter, mic,
                        "CLSI", ""])


@pytest.fixture()
def run(tmp_path):
    table, records = tmp_path / "my_clsi.csv", tmp_path / "records.csv"
    _write_table(table, USER_TABLE)
    _write_records(records)
    out = tmp_path / "work" / "out"
    data = json.loads(bridge.analyse(str(records), str(WEB / "breakpoints_eucast.csv"), str(out),
                                     user_breakpoints_path=str(table),
                                     names={"input": "records.csv", "table": "my_clsi.csv"}))
    return data, out


def test_custom_table_makes_clsi_results_checkable(run):
    data, _ = run
    assert data["custom_table"]["standards"] == ["CLSI"]
    assert data["custom_table"]["name"] == "my_clsi.csv"
    assert data["n_checkable"] == 22
    c2 = next(c for c in data["checks"] if c["code"] == "C2_NO_EDITION")
    assert c2["records"] == 6                      # Lab Bad's MIC 16 called S


def test_lab_table_currency(run):
    data, _ = run
    labs = {l["bioproject"]: l for l in data["lab_editions"]}
    assert labs["Lab Old"]["verdict"] == "older table"
    assert labs["Lab Old"]["best"] == ["synthetic-2020"]
    assert labs["Lab New"]["verdict"] == "current table"
    assert labs["Lab Bad"]["verdict"] == "many letters fit no table"


def test_report_documents_the_run(run):
    _, out = run
    text = (out / "adjudication_report.html").read_text()
    assert "Label adjudication report" in text
    assert "my_clsi.csv" in text and "records.csv" in text
    assert adjudication.sha256(out.parent.parent / "records.csv") in text
    assert "0.20" in text and "0.90" in text        # C4 thresholds stated


def test_table_that_repeats_eucast_rows_is_refused(tmp_path):
    base = (WEB / "breakpoints_eucast.csv").read_text().splitlines()
    dup = tmp_path / "dup.csv"
    dup.write_text(base[0] + "\n" + base[1] + "\n")
    with pytest.raises(Exception, match="duplicate"):
        adjudication.merge_tables(WEB / "breakpoints_eucast.csv", dup, tmp_path / "combined.csv")


def test_template_is_an_empty_table():
    assert adjudication.template_csv().strip() == ",".join(adjudication.COLUMNS)
