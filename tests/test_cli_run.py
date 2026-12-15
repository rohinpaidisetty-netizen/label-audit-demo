"""End-to-end CLI run on synthetic temporary files (no real data)."""

import csv
import hashlib
import json
import shutil
import subprocess

import pytest

from label_audit.cli import main

GROUP = "Synthetic group A (not real)"
BREAKPOINTS = (
    "standard,version,organism_group,drug,s_le,r_gt,r_ge,source\n"
    f"EUCAST,synthetic-1,{GROUP},notrealmycin,2,8,,synthetic test values - not real\n"
    f"EUCAST,synthetic-2,{GROUP},notrealmycin,1,4,,synthetic test values - not real\n"
)
OUTPUTS = ("flags.csv", "bioproject_summary.csv", "report.html", "run_record.json")


def _records():
    lines = [
        "record_id,biosample,bioproject,organism,drug,letter,mic,"
        "standard,standard_version"
    ]
    # PRJSWAP: 20 records with S and R exchanged.
    for i in range(20):
        letter, mic = ("R", "0.5") if i % 2 else ("S", "16")
        lines.append(f"s{i},SAMS{i},PRJSWAP,{GROUP},notrealmycin,{letter},{mic},,")
    lines += [
        f"c1,SAMC1,PRJMIX,{GROUP},notrealmycin,S,16,EUCAST,synthetic-2",
        f"c3,SAMC3,PRJMIX,{GROUP},notrealmycin,S,2,EUCAST,",
        f"d1,SAMD,PRJMIX,{GROUP},notrealmycin,S,0.5,,",
        f"d2,SAMD,PRJMIX,{GROUP},notrealmycin,R,0.5,,",
        f"f1,SAMF,PRJMIX,{GROUP},notrealmycin,SR,0.5,,",
        f"n1,SAMN,PRJMIX,{GROUP},notrealmycin,not defined,0.5,,",
        f"k1,SAMK,PRJMIX,{GROUP},notrealmycin,S,16,CLSI,synthetic-1",
    ]
    return "\n".join(lines) + "\n"


def _inputs(tmp_path):
    records = tmp_path / "records.csv"
    breakpoints = tmp_path / "breakpoints.csv"
    records.write_text(_records(), encoding="utf-8")
    breakpoints.write_text(BREAKPOINTS, encoding="utf-8")
    return records, breakpoints


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_run_end_to_end(tmp_path, capsys):
    records, breakpoints = _inputs(tmp_path)
    out = tmp_path / "out" / "nested"
    code = main(["run", str(records), "--breakpoints", str(breakpoints), "--out", str(out)])
    assert code == 0
    line = capsys.readouterr().out
    assert "27 records, 47 flag rows, 25 records with at least one flag" in line
    for name in OUTPUTS:
        assert (out / name).is_file(), name

    run_record = json.loads((out / "run_record.json").read_text())
    assert run_record["inputs"]["records"]["sha256"] == _sha(records)
    assert run_record["inputs"]["breakpoints"]["sha256"] == _sha(breakpoints)
    assert run_record["package_version"] == "0.5.0"
    assert run_record["breakpoints_loaded"] == [
        {"standard": "EUCAST", "version": "synthetic-1"},
        {"standard": "EUCAST", "version": "synthetic-2"},
    ]
    assert run_record["c4_thresholds"] == {
        "min_n": 20, "max_agreement": 0.2, "min_swapped_agreement": 0.9,
    }
    assert run_record["timestamp_utc"].endswith("+00:00")
    assert "git_commit" in run_record
    assert run_record["blank_standard"] == "eucast"
    assert run_record["sdd_mapping"] == "as-i"

    with (out / "flags.csv").open(newline="") as handle:
        flags = list(csv.DictReader(handle))
    assert len(flags) == 47
    assert len({f["record_id"] for f in flags}) == 25
    by_check = {}
    for f in flags:
        by_check.setdefault(f["check"], set()).add(f["record_id"])
    assert by_check["C1_LETTER_MIC"] == {"c1"}
    assert by_check["C3_OLD_EDITION"] == {"c3"}
    assert len(by_check["C4_SWAP"]) == 20
    assert by_check["C5_DUPLICATE"] == {"d1", "d2"}
    assert by_check["C6_FORMAT"] == {"f1"}
    recorded = {f["record_id"]: f["standard_recorded"] for f in flags}
    assert recorded["c1"] == "EUCAST" and recorded["d1"] == "" and recorded["s0"] == ""
    assert "k1" not in {f["record_id"] for f in flags}
    assert "n1" not in {f["record_id"] for f in flags}

    with (out / "bioproject_summary.csv").open(newline="") as handle:
        summary = {r["bioproject"]: r for r in csv.DictReader(handle)}
    assert summary["PRJSWAP"]["c4_result"] == "flagged"
    assert summary["PRJSWAP"]["n"] == "20"
    assert summary["PRJSWAP"]["agreement"] == "0.0000"
    assert summary["PRJMIX"]["c4_result"] == "too few"

    page = (out / "report.html").read_text()
    assert "PRJSWAP" in page and "C4_SWAP" in page
    assert "no CLSI rows in breakpoint table" in page
    assert "letter not defined" in page
    assert "25 records with at least one flag" in page
    assert "<p>SDD mapping: as-i.</p>" in page
    assert "<th>recorded blank</th>" in page
    assert (
        "<tr><td>C2_NO_EDITION</td><td>22</td><td>1</td><td>0</td><td>21</td>"
        "<td>0</td></tr>"
    ) in page


def test_run_blank_standard_skip(tmp_path, capsys):
    records, breakpoints = _inputs(tmp_path)
    out = tmp_path / "out"
    code = main(["run", str(records), "--breakpoints", str(breakpoints),
                 "--out", str(out), "--blank-standard", "skip"])
    assert code == 0
    assert "27 records, 5 flag rows, 4 records with at least one flag" in (
        capsys.readouterr().out
    )
    with (out / "flags.csv").open(newline="") as handle:
        flags = list(csv.DictReader(handle))
    by_check = {}
    for f in flags:
        by_check.setdefault(f["check"], set()).add(f["record_id"])
    assert by_check == {
        "C1_LETTER_MIC": {"c1"},
        "C2_NO_EDITION": {"c1"},
        "C3_OLD_EDITION": {"c3"},
        "C5_DUPLICATE": {"d1", "d2"},
    }
    run_record = json.loads((out / "run_record.json").read_text())
    assert run_record["blank_standard"] == "skip"
    page = (out / "report.html").read_text()
    assert "<td>no standard recorded</td><td>24</td>" in page


def test_run_blank_standard_rejects_other_values(tmp_path):
    records, breakpoints = _inputs(tmp_path)
    with pytest.raises(SystemExit) as exc:
        main(["run", str(records), "--breakpoints", str(breakpoints),
              "--out", str(tmp_path / "o"), "--blank-standard", "clsi"])
    assert exc.value.code == 2


def test_run_bad_breakpoints(tmp_path, capsys):
    records, breakpoints = _inputs(tmp_path)
    breakpoints.write_text("standard,version\n", encoding="utf-8")
    code = main(["run", str(records), "--breakpoints", str(breakpoints), "--out", str(tmp_path / "o")])
    assert code == 2
    assert "missing columns" in capsys.readouterr().err
    assert not (tmp_path / "o").exists()


def test_console_script_run(tmp_path):
    records, breakpoints = _inputs(tmp_path)
    exe = shutil.which("label-audit")
    assert exe is not None
    out = tmp_path / "out"
    result = subprocess.run(
        [exe, "run", str(records), "--breakpoints", str(breakpoints), "--out", str(out)],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    assert all((out / name).is_file() for name in OUTPUTS)


SDD_BREAKPOINTS = (
    "standard,version,organism_group,drug,s_le,r_gt,r_ge,source,middle_category\n"
    f"CLSI,synthetic-1,{GROUP},notrealmycin,2,,8,synthetic test values - not real,SDD\n"
    f"CLSI,synthetic-1,{GROUP},fakeacillin,2,,8,synthetic test values - not real,\n"
)


def _sdd_inputs(tmp_path):
    records = tmp_path / "records.csv"
    breakpoints = tmp_path / "breakpoints.csv"
    lines = ["record_id,biosample,bioproject,organism,drug,letter,mic,standard,standard_version"]
    for i, (drug, letter) in enumerate(
        [("notrealmycin", "SDD"), ("notrealmycin", "I"), ("notrealmycin", "NS"),
         ("fakeacillin", "SDD"), ("fakeacillin", "intermediate"), ("fakeacillin", "NS")]
    ):
        lines.append(f"x{i},SAMX{i},PRJX,{GROUP},{drug},{letter},4,CLSI,synthetic-1")
    records.write_text("\n".join(lines) + "\n", encoding="utf-8")
    breakpoints.write_text(SDD_BREAKPOINTS, encoding="utf-8")
    return records, breakpoints


def _flag_ids(out):
    with (out / "flags.csv").open(newline="") as handle:
        return {(f["record_id"], f["check"], f["implied_letter"]) for f in csv.DictReader(handle)}


def test_run_sdd_mapping_as_i_and_strict(tmp_path, capsys):
    records, breakpoints = _sdd_inputs(tmp_path)
    base = ["run", str(records), "--breakpoints", str(breakpoints)]

    assert main(base + ["--out", str(tmp_path / "default")]) == 0
    assert main(base + ["--out", str(tmp_path / "as_i"), "--sdd-mapping", "as-i"]) == 0
    assert main(base + ["--out", str(tmp_path / "strict"), "--sdd-mapping", "strict"]) == 0
    capsys.readouterr()

    assert _flag_ids(tmp_path / "default") == set()
    for name in ("flags.csv", "bioproject_summary.csv"):
        assert (tmp_path / "default" / name).read_bytes() == (
            tmp_path / "as_i" / name
        ).read_bytes()
    assert _flag_ids(tmp_path / "strict") == {
        ("x1", "C1_LETTER_MIC", "SDD"),
        ("x1", "C2_NO_EDITION", "SDD"),
        ("x3", "C1_LETTER_MIC", "I"),
        ("x3", "C2_NO_EDITION", "I"),
    }

    for name, mode in (("default", "as-i"), ("as_i", "as-i"), ("strict", "strict")):
        out = tmp_path / name
        assert json.loads((out / "run_record.json").read_text())["sdd_mapping"] == mode
        assert f"<p>SDD mapping: {mode}.</p>" in (out / "report.html").read_text()


def test_run_sdd_mapping_rejects_other_values(tmp_path):
    records, breakpoints = _inputs(tmp_path)
    with pytest.raises(SystemExit) as exc:
        main(["run", str(records), "--breakpoints", str(breakpoints),
              "--out", str(tmp_path / "o"), "--sdd-mapping", "as-r"])
    assert exc.value.code == 2


def test_run_api_sdd_mapping(tmp_path, capsys):
    from label_audit.cli import run

    records, breakpoints = _sdd_inputs(tmp_path)
    assert run(records, breakpoints, tmp_path / "o", sdd_mapping="strict") == 0
    assert json.loads((tmp_path / "o" / "run_record.json").read_text())["sdd_mapping"] == "strict"
