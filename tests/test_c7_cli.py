"""C7 through label-audit run, on synthetic fixtures only."""

import csv
import hashlib
import json
from pathlib import Path

import pytest

from label_audit.checks.calibration import UNIT_COLUMNS
from label_audit.cli import main

FIXTURES = Path(__file__).parent / "fixtures"
RECORDS = FIXTURES / "c7_records_synthetic.csv"
BREAKPOINTS = FIXTURES / "breakpoints_synthetic.csv"
REFERENCE = FIXTURES / "mic_reference_synthetic.csv"
# flags.csv and bioproject_summary.csv written by the 0.3.0 base branch for
# RECORDS and BREAKPOINTS.
BASELINE = FIXTURES / "c7_baseline"


def _run(out, *extra):
    return main(
        ["run", str(RECORDS), "--breakpoints", str(BREAKPOINTS), "--out", str(out),
         *extra]
    )


def _units(out):
    with (out / "c7_units.csv").open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        assert tuple(reader.fieldnames) == UNIT_COLUMNS
        return {(r["group"], r["drug"]): r for r in reader}


@pytest.mark.parametrize("extra", [(), ("--c7-min-n", "10")])
def test_without_reference_outputs_match_base_branch(tmp_path, extra):
    out = tmp_path / "out"
    assert _run(out, *extra) == 0
    for name in ("flags.csv", "bioproject_summary.csv"):
        assert (out / name).read_bytes() == (BASELINE / name).read_bytes(), name
    assert not (out / "c7_units.csv").exists()
    assert "C7" not in (out / "report.html").read_text()
    record = json.loads((out / "run_record.json").read_text())
    assert record["c7"] == {"ran": False, "reason": "skipped: no --mic-reference given"}
    assert "mic_reference" not in record["inputs"]


def test_with_reference_leaves_label_outputs_alone(tmp_path):
    out = tmp_path / "out"
    assert _run(out, "--mic-reference", str(REFERENCE)) == 0
    for name in ("flags.csv", "bioproject_summary.csv"):
        assert (out / name).read_bytes() == (BASELINE / name).read_bytes(), name


def test_with_reference(tmp_path, capsys):
    out = tmp_path / "out"
    assert _run(out, "--mic-reference", str(REFERENCE)) == 0
    assert "7 C7 units" in capsys.readouterr().out

    units = _units(out)
    assert {k: u["flag"] for k, u in units.items()} == {
        ("PRJSYN1", "notrealmycin"): "C7_NO_REFERENCE",
        ("PRJSYN1", "testdrug_a"): "C7_OK",
        ("PRJSYN1", "testdrug_b"): "C7_TRUNCATED_RANGE",
        ("PRJSYN1", "testdrug_c"): "C7_INSUFFICIENT",
        ("PRJSYN1", "testdrug_d"): "C7_NO_REFERENCE",
        ("PRJSYN2", "notrealmycin"): "C7_NO_REFERENCE",
        ("PRJSYN2", "testdrug_a"): "C7_MODE_SHIFT",
    }
    ok = units[("PRJSYN1", "testdrug_a")]
    assert (ok["n_mic"], ok["n_window"], ok["n_offgrid"]) == ("70", "60", "2")
    assert (ok["unit_mode"], ok["ref_mode"], ok["ecoff"]) == ("0.5", "0.25", "1")
    assert ok["shift_log2"] == "1"
    assert ok["share_left_censored_above_mode"] == "0.0000"
    shifted = units[("PRJSYN2", "testdrug_a")]
    assert shifted["reason"] == (
        "mode shifted up: wild-type mode 2 mg/L vs reference 0.25 mg/L "
        "(+3 dilutions), n = 60"
    )
    assert units[("PRJSYN1", "testdrug_b")]["share_left_censored_above_mode"] == "0.8000"

    page = (out / "report.html").read_text()
    assert "<h2>MIC calibration (C7)</h2>" in page
    for flag, n in (
        ("C7_NO_REFERENCE", 3), ("C7_TRUNCATED_RANGE", 1), ("C7_INSUFFICIENT", 1),
        ("C7_MODE_SHIFT", 1), ("C7_OK", 1),
    ):
        assert f"<tr><td>{flag}</td><td>{n}</td></tr>" in page

    record = json.loads((out / "run_record.json").read_text())
    assert record["inputs"]["mic_reference"] == {
        "path": str(REFERENCE),
        "sha256": hashlib.sha256(REFERENCE.read_bytes()).hexdigest(),
    }
    assert record["c7"] == {
        "ran": True,
        "reference_sources": [
            {"source": "invented test values - not real", "accessed": "2026-01-01"}
        ],
        "min_n": 50,
        "thresholds": {
            "grid_tolerance": 0.05,
            "window_low": "ref_mode / 8",
            "window_high": "4 * ecoff",
            "peak_min_share": 0.2,
            "truncated_share": 0.5,
            "mode_shift_log2": 2,
        },
    }


def test_min_n_option(tmp_path):
    out = tmp_path / "out"
    assert _run(out, "--mic-reference", str(REFERENCE), "--c7-min-n", "4") == 0
    assert _units(out)[("PRJSYN1", "testdrug_c")]["flag"] == "C7_OK"
    assert json.loads((out / "run_record.json").read_text())["c7"]["min_n"] == 4


@pytest.mark.parametrize("value", ["0", "-3", "ten"])
def test_min_n_must_be_positive_whole_number(tmp_path, value):
    with pytest.raises(SystemExit):
        _run(tmp_path / "out", "--c7-min-n", value)


def test_bad_reference_exits_2(tmp_path, capsys):
    bad = tmp_path / "ref.csv"
    bad.write_text("species,drug\n", encoding="utf-8")
    assert _run(tmp_path / "out", "--mic-reference", str(bad)) == 2
    assert "missing columns" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()
