"""The optional test_year column in records (synthetic data only)."""

import csv

import pytest

from label_audit.cli import main
from label_audit.records import load_records, parse_test_year

GROUP = "Synthetic group A (not real)"
BREAKPOINTS = (
    "standard,version,organism_group,drug,s_le,r_gt,r_ge,source\n"
    f"EUCAST,fake-1,{GROUP},testdrug_a,1,4,,synthetic test values - not real\n"
)


@pytest.mark.parametrize(
    "text, expected",
    [
        ("2012", 2012),
        (" 1900 ", 1900),
        ("2100", 2100),
        ("", None),
        ("1899", None),
        ("2101", None),
        ("20x1", None),
        ("2012.0", None),
        ("+2012", None),
        ("12", None),
    ],
)
def test_parse_test_year(text, expected):
    assert parse_test_year(text) == expected


def _write(tmp_path, years):
    lines = ["record_id,biosample,bioproject,organism,drug,letter,mic,test_year"]
    for i, year in enumerate(years):
        lines.append(f"r{i},SAMFAKE{i},PRJFAKE,{GROUP},testdrug_a,S,0.5,{year}")
    path = tmp_path / "records.csv"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_load_records_reads_test_year(tmp_path):
    records = load_records(_write(tmp_path, ["2012", "", "20x1"]))
    assert [r.test_year for r in records] == [2012, None, None]
    assert [r.test_year_unreadable for r in records] == [False, False, True]


def test_unreadable_test_year_gives_c6_only(tmp_path, capsys):
    records = _write(tmp_path, ["2012", "", "20x1", "1850"])
    breakpoints = tmp_path / "breakpoints.csv"
    breakpoints.write_text(BREAKPOINTS, encoding="utf-8")
    out = tmp_path / "out"
    assert main(["run", str(records), "--breakpoints", str(breakpoints),
                 "--out", str(out)]) == 0
    capsys.readouterr()
    with (out / "flags.csv").open(newline="") as handle:
        flags = list(csv.DictReader(handle))
    assert [(f["record_id"], f["check"], f["reason"]) for f in flags] == [
        ("r2", "C6_FORMAT", "unreadable test_year"),
        ("r3", "C6_FORMAT", "unreadable test_year"),
    ]
    # Still checkable: the other checks are unaffected.
    assert "<tr><td>checkable</td><td>4</td></tr>" in (out / "report.html").read_text()
