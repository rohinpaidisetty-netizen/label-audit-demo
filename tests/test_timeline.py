"""Breakpoint editions by period, on synthetic fixtures only.

The synthetic table has four EUCAST editions of testdrug_a: fake-0 (S<=4,
R>8), fake-1 and fake-2 (both S<=1, R>4) and fake-3 (S<=0.25, R>1). fake-1
and fake-2 form one regime. The dates put fake-0 at 2000, the fake-1/fake-2
regime at 2005 to 2016 and fake-3 from 2016. fake-1 alone would end in mid
2010, before the 2011-2013 period starts. An MIC of 2 reads S, I, I, R.
"""

import csv
import hashlib
import json
from pathlib import Path

import pytest

from label_audit.breakpoints import load_breakpoints
from label_audit.checks.common import Table
from label_audit.cli import main
from label_audit.records import load_records
from label_audit.timeline import (
    COLUMNS,
    EditionDatesError,
    build,
    load_edition_dates,
    period_bounds,
    regimes,
)

FIXTURES = Path(__file__).parent / "fixtures"
BREAKPOINTS = FIXTURES / "breakpoints_timeline_synthetic.csv"
DATES = FIXTURES / "edition_dates_synthetic.csv"
GROUP = "Synthetic group T (not real)"
BASELINE = FIXTURES / "c7_baseline"

def _write_records(tmp_path, rows, header_year=True):
    """rows: (bioproject, test_year, mic, letter[, drug])."""
    tmp_path.mkdir(parents=True, exist_ok=True)
    lines = ["record_id,biosample,bioproject,organism,drug,letter,mic,standard"
             + (",test_year" if header_year else "")]
    for i, (project, year, mic, letter, *drug) in enumerate(rows):
        drug = drug[0] if drug else "testdrug_a"
        line = f"r{i},SAMFAKE{i},{project},{GROUP},{drug},{letter},{mic},EUCAST"
        if header_year:
            line += f",{year}"
        lines.append(line)
    path = tmp_path / "records.csv"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _table():
    return Table(load_breakpoints(BREAKPOINTS))


def _build(tmp_path, rows, dates=True, **kw):
    records = load_records(_write_records(tmp_path, rows))
    return build(records, _table(), dates=load_edition_dates(DATES) if dates else None,
                 **kw)


def _one(tmp_path, rows, dates=True):
    units = _build(tmp_path, rows, dates)
    assert len(units) == 1
    return units[0]


def test_period_bounds():
    assert period_bounds(2008, 2008, 3) == (2008, 2010)
    assert period_bounds(2012, 2008, 3) == (2011, 2013)
    assert period_bounds(2007, 2008, 3) == (2005, 2007)
    assert period_bounds(2003, 2008, 3) == (2002, 2004)
    assert period_bounds(2012, 2008, 1) == (2012, 2012)
    assert period_bounds(2019, 2010, 5) == (2015, 2019)


def test_regimes_merge_identical_consecutive_editions():
    rows = _table().editions("EUCAST", "testdrug_a", GROUP)
    assert [[r.version for r in g] for g in regimes(rows)] == [
        ["fake-0"], ["fake-1", "fake-2"], ["fake-3"],
    ]


def test_current_regime_merging(tmp_path):
    # fake-1 alone ended before 2011, but fake-1 and fake-2 are one regime,
    # in force 2005-2016, so this is CURRENT and not UNDECIDED.
    unit = _one(tmp_path, [("PRJ", 2012, "2", "I"), ("PRJ", 2013, "0.125", "S")])
    assert unit.period == "2011-2013"
    assert (unit.n_records, unit.n_discriminating) == (2, 1)
    assert unit.consistent == ["fake-1", "fake-2"]
    assert unit.in_force == [["fake-1", "fake-2"]]
    assert unit.verdict == "CURRENT"
    assert unit.best == [] and unit.best_share is None


def test_current_when_next_regime_starts_inside_period(tmp_path):
    # 2014-2016: fake-1/fake-2 until 2016-01-01, then fake-3.
    unit = _one(tmp_path, [("PRJ", 2015, "2", "R")])
    assert unit.in_force == [["fake-1", "fake-2"], ["fake-3"]]
    assert unit.consistent == ["fake-3"]
    assert unit.verdict == "CURRENT"


def test_behind(tmp_path):
    unit = _one(tmp_path, [("PRJ", 2018, "2", "I")])
    assert unit.period == "2017-2019"
    assert unit.in_force == [["fake-3"]]
    assert unit.verdict == "BEHIND"
    assert "replaced before 2017-2019 began" in unit.reason


def test_ahead_before_period_start(tmp_path):
    # 2003 falls in 2002-2004, on the grid that starts at 2008.
    unit = _one(tmp_path, [("PRJ", 2003, "2", "R")])
    assert unit.period == "2002-2004"
    assert unit.consistent == ["fake-3"]
    assert unit.in_force == [["fake-0"]]
    assert unit.verdict == "AHEAD"


def test_mixed_reports_best_editions(tmp_path):
    unit = _one(tmp_path, [("PRJ", 2012, "2", "I"), ("PRJ", 2012, "2", "R"),
                           ("PRJ", 2011, "2", "I")])
    assert unit.consistent == []
    assert unit.best == ["fake-1", "fake-2"]
    assert unit.best_share == pytest.approx(2 / 3)
    assert unit.as_row()[COLUMNS.index("best_share")] == "0.6667"
    assert unit.verdict == "MIXED"


def test_undecided_no_discriminating_records(tmp_path):
    unit = _one(tmp_path, [("PRJ", 2012, "0.125", "S"), ("PRJ", 2012, "0.06", "S")])
    assert unit.n_discriminating == 0
    assert unit.consistent == ["fake-0", "fake-1", "fake-2", "fake-3"]
    assert unit.verdict == "UNDECIDED"


def test_undecided_in_force_and_replaced(tmp_path):
    # MIC 8 R fits fake-1, fake-2 and fake-3; in 2017-2019 fake-3 is in force
    # and fake-1/fake-2 were replaced before the period began.
    unit = _one(tmp_path, [("PRJ", 2018, "8", "R")])
    assert unit.n_discriminating == 1
    assert unit.consistent == ["fake-1", "fake-2", "fake-3"]
    assert unit.verdict == "UNDECIDED"


def test_verdict_order_and_columns():
    from label_audit.timeline import VERDICTS

    assert VERDICTS == ("CURRENT", "BEHIND", "AHEAD", "NARROWED", "MIXED",
                        "NO_FIT", "UNDECIDED")
    assert COLUMNS[COLUMNS.index("n_discriminating") + 1] == "n_no_edition"


def test_no_edition_record_does_not_empty_consistent(tmp_path):
    # MIC 0.125 read R fits no edition (C2); the I still decides the unit.
    unit = _one(tmp_path, [("PRJ", 2012, "2", "I"), ("PRJ", 2012, "0.125", "R")])
    assert (unit.n_records, unit.n_discriminating, unit.n_no_edition) == (2, 1, 1)
    assert unit.consistent == ["fake-1", "fake-2"]
    assert unit.verdict == "CURRENT"
    assert unit.reason.endswith("1 of 2 letters fit no edition and were left out.")
    row = unit.as_row()
    assert row[COLUMNS.index("n_no_edition")] == 1


def test_no_edition_records_left_out_of_best(tmp_path):
    unit = _one(tmp_path, [("PRJ", 2012, "2", "I"), ("PRJ", 2012, "2", "I"),
                           ("PRJ", 2012, "2", "R"), ("PRJ", 2012, "0.125", "R")])
    assert unit.verdict == "MIXED"
    assert unit.n_no_edition == 1
    assert unit.best == ["fake-1", "fake-2"]
    assert unit.best_share == pytest.approx(2 / 3)
    assert "need different EUCAST editions" in unit.reason
    assert "1 of 4 letters fit no edition" in unit.reason


def test_no_edition_records_are_not_discriminating(tmp_path):
    unit = _one(tmp_path, [("PRJ", 2012, "0.125", "S"), ("PRJ", 2012, "0.125", "R")])
    assert (unit.n_discriminating, unit.n_no_edition) == (0, 1)
    assert unit.verdict == "UNDECIDED"


@pytest.mark.parametrize("dates", [True, False])
def test_no_fit(tmp_path, dates):
    unit = _one(tmp_path, [("PRJ", 2012, "0.125", "R"), ("PRJ", 2012, "0.06", "I")],
                dates=dates)
    assert (unit.n_records, unit.n_no_edition, unit.n_discriminating) == (2, 2, 0)
    assert unit.verdict == "NO_FIT"
    assert unit.consistent == [] and unit.best == [] and unit.best_share is None
    assert unit.reason == "None of the 2 letters fits any EUCAST edition."


@pytest.mark.parametrize(
    "rows, verdict",
    [
        ([("PRJ", 2012, "2", "I")], "NARROWED"),
        ([("PRJ", 2012, "8", "R")], "NARROWED"),
        ([("PRJ", 2012, "2", "I"), ("PRJ", 2012, "2", "R")], "MIXED"),
        ([("PRJ", 2012, "0.125", "S")], "UNDECIDED"),
    ],
)
def test_without_dates(tmp_path, rows, verdict):
    unit = _one(tmp_path, rows, dates=False)
    assert unit.verdict == verdict
    assert unit.in_force == []
    assert unit.as_row()[COLUMNS.index("in_force")] == ""


def test_units_split_by_group_period_and_drug(tmp_path):
    units = _build(tmp_path, [
        ("PRJB", 2012, "2", "I"), ("PRJA", 2012, "2", "I"), ("PRJA", 2010, "2", "I"),
        ("PRJA", 2012, "2", "I", "testdrug_b"),
    ], dates=False)
    assert [(u.group, u.period, u.drug) for u in units] == [
        ("PRJA", "2008-2010", "testdrug_a"),
        ("PRJA", "2011-2013", "testdrug_a"),
        ("PRJA", "2011-2013", "testdrug_b"),
        ("PRJB", "2011-2013", "testdrug_a"),
    ]


def test_period_settings(tmp_path):
    units = _build(tmp_path, [("PRJ", 2012, "2", "I")], period_start=2010,
                   period_years=5)
    assert units[0].period == "2010-2014"


def test_only_checkable_records_with_a_year_count(tmp_path):
    units = _build(tmp_path, [
        ("PRJ", 2012, "2", "I"),
        ("PRJ", "", "2", "R"),          # no test_year
        ("PRJ", "20x1", "2", "R"),      # unreadable test_year
        ("PRJ", 2012, "", "R"),         # no MIC: not checkable
        ("PRJ", 2012, "2", "R", "testdrug_z"),  # no breakpoint
    ])
    assert len(units) == 1 and units[0].n_records == 1


def test_no_readable_year_gives_none(tmp_path):
    assert _build(tmp_path, [("PRJ", "", "2", "I")]) is None


def test_missing_dates_error(tmp_path):
    dates = load_edition_dates(DATES)
    del dates[("EUCAST", "fake-3")]
    del dates[("EUCAST", "fake-0")]
    records = load_records(_write_records(tmp_path, [("PRJ", 2012, "2", "I")]))
    with pytest.raises(EditionDatesError,
                       match="edition dates missing for: EUCAST fake-0, EUCAST fake-3"):
        build(records, _table(), dates=dates)


def test_out_of_order_dates_error(tmp_path):
    dates = load_edition_dates(DATES)
    dates[("EUCAST", "fake-2")] = dates[("EUCAST", "fake-1")].replace(year=2004)
    records = load_records(_write_records(tmp_path, [("PRJ", 2012, "2", "I")]))
    with pytest.raises(EditionDatesError,
                       match=r"EUCAST edition dates are out of order for .*testdrug_a: "
                             r"fake-2 \(2004-01-01\) comes after fake-1 \(2005-01-01\)"):
        build(records, _table(), dates=dates)
    # Equal dates are allowed.
    dates[("EUCAST", "fake-2")] = dates[("EUCAST", "fake-1")]
    assert build(records, _table(), dates=dates)[0].verdict == "CURRENT"


def test_cli_out_of_order_dates(tmp_path, capsys):
    dates = tmp_path / "dates.csv"
    dates.write_text(
        DATES.read_text(encoding="utf-8").replace("fake-3,2016-01-01", "fake-3,2009-01-01"),
        encoding="utf-8",
    )
    records = _write_records(tmp_path, [("PRJ", 2012, "2", "I")])
    code, out = _run(tmp_path, records, "--edition-dates", str(dates))
    assert code == 2
    err = capsys.readouterr().err
    assert "EUCAST edition dates are out of order" in err
    assert "fake-3 (2009-01-01) comes after fake-2 (2010-06-01)" in err
    assert not out.exists()


def test_unused_editions_need_no_date(tmp_path):
    # fake-9 (testdrug_b) has no date, but no unit uses it.
    assert _one(tmp_path, [("PRJ", 2012, "2", "I")]).verdict == "CURRENT"


@pytest.mark.parametrize(
    "text, message",
    [
        ("standard,version\nEUCAST,fake-1\n", "missing columns: effective_date"),
        ("standard,version,effective_date\nEUCAST,fake-1,2010/01/01\n", "YYYY-MM-DD"),
        ("standard,version,effective_date\nEUCAST,fake-1,2010-02-30\n", "YYYY-MM-DD"),
        ("standard,version,effective_date\nEUCAST,fake-1,2010-01-01\n"
         "eucast,fake-1,2011-01-01\n", "listed twice"),
    ],
)
def test_bad_dates_file(tmp_path, text, message):
    path = tmp_path / "dates.csv"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(EditionDatesError, match=message):
        load_edition_dates(path)


def _run(tmp_path, records, *extra, out="out"):
    out = tmp_path / out
    code = main(["run", str(records), "--breakpoints", str(BREAKPOINTS),
                 "--out", str(out), *extra])
    return code, out


def test_cli_outputs(tmp_path, capsys):
    records = _write_records(tmp_path, [
        ("PRJCUR", 2012, "2", "I"), ("PRJBEH", 2018, "2", "I"),
        ("PRJAHD", 2003, "2", "R"), ("PRJMIX", 2012, "2", "I"),
        ("PRJMIX", 2012, "2", "R"), ("PRJUND", 2012, "0.125", "S"),
        ("PRJCUR", 2012, "0.125", "R"), ("PRJNOF", 2012, "0.125", "R"),
    ])
    code, out = _run(tmp_path, records, "--edition-dates", str(DATES))
    assert code == 0
    assert "6 timeline units" in capsys.readouterr().out
    with (out / "edition_timeline.csv").open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        assert tuple(reader.fieldnames) == COLUMNS
        rows = {r["group"]: r for r in reader}
    assert {g: r["verdict"] for g, r in rows.items()} == {
        "PRJAHD": "AHEAD", "PRJBEH": "BEHIND", "PRJCUR": "CURRENT",
        "PRJMIX": "MIXED", "PRJNOF": "NO_FIT", "PRJUND": "UNDECIDED",
    }
    cur = rows["PRJCUR"]
    assert (cur["n_records"], cur["n_discriminating"], cur["n_no_edition"]) == (
        "2", "1", "1",
    )
    assert cur["period"] == "2011-2013" and cur["standard"] == "EUCAST"
    assert cur["organism"] == GROUP and cur["drug"] == "testdrug_a"
    assert cur["consistent_editions"] == "fake-1;fake-2"
    assert cur["in_force"] == "fake-1;fake-2"
    # One I and one R: each regime admits one of the two letters.
    assert rows["PRJMIX"]["best_editions"] == "fake-1;fake-2;fake-3"
    assert rows["PRJMIX"]["best_share"] == "0.5000"
    assert rows["PRJMIX"]["consistent_editions"] == ""

    page = (out / "report.html").read_text()
    assert "<h2>Breakpoint editions by period</h2>" in page
    assert "<tr><td>CURRENT</td><td>1</td></tr>" in page
    assert "<tr><td>UNDECIDED</td><td>1</td></tr>" in page
    assert "<tr><td>NARROWED</td><td>0</td></tr>" in page
    assert "<tr><td>NO_FIT</td><td>1</td></tr>" in page
    assert page.index("<td>NO_FIT</td><td>1</td>") < page.index(
        "<td>UNDECIDED</td><td>1</td>")
    assert "<th>fit no edition</th>" in page and "<td>PRJNOF</td>" in page
    assert "<td>PRJMIX</td>" in page and "<td>PRJUND</td>" not in page

    record = json.loads((out / "run_record.json").read_text())
    assert record["edition_timeline"] == {
        "ran": True,
        "period_years": 3,
        "period_start": 2008,
        "edition_dates": {
            "path": str(DATES),
            "sha256": hashlib.sha256(DATES.read_bytes()).hexdigest(),
        },
    }


def test_cli_without_dates_and_period_options(tmp_path, capsys):
    records = _write_records(tmp_path, [("PRJ", 2012, "2", "I")])
    code, out = _run(tmp_path, records, "--period-years", "2", "--period-start", "2011")
    assert code == 0
    with (out / "edition_timeline.csv").open(newline="", encoding="utf-8") as handle:
        (row,) = list(csv.DictReader(handle))
    assert (row["period"], row["verdict"], row["in_force"]) == (
        "2011-2012", "NARROWED", "",
    )
    record = json.loads((out / "run_record.json").read_text())["edition_timeline"]
    assert record == {"ran": True, "period_years": 2, "period_start": 2011,
                      "edition_dates": None}


def test_cli_missing_dates(tmp_path, capsys):
    dates = tmp_path / "dates.csv"
    dates.write_text("standard,version,effective_date\nEUCAST,fake-1,2005-01-01\n",
                     encoding="utf-8")
    records = _write_records(tmp_path, [("PRJ", 2012, "2", "I")])
    code, out = _run(tmp_path, records, "--edition-dates", str(dates))
    assert code == 2
    err = capsys.readouterr().err
    assert "edition dates missing for: EUCAST fake-0, EUCAST fake-2, EUCAST fake-3" in err
    assert not out.exists()


def test_cli_bad_period_years(tmp_path):
    records = _write_records(tmp_path, [("PRJ", 2012, "2", "I")])
    with pytest.raises(SystemExit) as exc:
        _run(tmp_path, records, "--period-years", "0")
    assert exc.value.code == 2


def test_cli_unreadable_year_only(tmp_path, capsys):
    records = _write_records(tmp_path, [("PRJ", 2012, "2", "I"), ("PRJ", "20x1", "2", "R")])
    code, out = _run(tmp_path, records)
    assert code == 0
    with (out / "flags.csv").open(newline="") as handle:
        c6 = [f for f in csv.DictReader(handle) if f["check"] == "C6_FORMAT"]
    assert [(f["record_id"], f["reason"]) for f in c6] == [("r1", "unreadable test_year")]
    with (out / "edition_timeline.csv").open(newline="", encoding="utf-8") as handle:
        assert [r["n_records"] for r in csv.DictReader(handle)] == ["1"]


def test_absent_test_year_leaves_outputs_unchanged(tmp_path, capsys):
    # The C7 fixture has no test_year column; compare with the base branch.
    out = tmp_path / "out"
    assert main(["run", str(FIXTURES / "c7_records_synthetic.csv"), "--breakpoints",
                 str(FIXTURES / "breakpoints_synthetic.csv"), "--out", str(out),
                 "--edition-dates", str(DATES)]) == 0
    for name in ("flags.csv", "bioproject_summary.csv", "report.html"):
        assert (out / name).read_bytes() == (BASELINE / name).read_bytes(), name
    assert not (out / "edition_timeline.csv").exists()
    assert "timeline units" not in capsys.readouterr().out
    record = json.loads((out / "run_record.json").read_text())["edition_timeline"]
    assert record["ran"] is False
    assert record["reason"] == "skipped: no record has a readable test_year"


def test_blank_test_year_column_matches_no_column(tmp_path, capsys):
    rows = [("PRJ", "", "2", "I"), ("PRJ", "", "16", "S"), ("PRJ", "", "0.5", "S")]
    with_col = _write_records(tmp_path / "a", rows)
    without = _write_records(tmp_path / "b", rows, header_year=False)
    _, out_a = _run(tmp_path, with_col, out="oa")
    _, out_b = _run(tmp_path, without, out="ob")
    for name in ("flags.csv", "bioproject_summary.csv", "report.html"):
        assert (out_a / name).read_bytes() == (out_b / name).read_bytes(), name
    assert not (out_a / "edition_timeline.csv").exists()
