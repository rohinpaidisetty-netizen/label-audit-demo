"""import-ncbi on a synthetic file in NCBI's antibiogram layout (no real data)."""

import csv
import hashlib
import json
from pathlib import Path

import pytest

from label_audit.cli import main
from label_audit.ncbi import (
    NCBIImportError,
    header_key,
    import_ncbi,
    import_standard,
    load_organism_map,
)
from label_audit.records import load_records

FIXTURES = Path(__file__).parent / "fixtures"
SYNTHETIC_TSV = FIXTURES / "ncbi_antibiogram_synthetic.tsv"
BREAKPOINTS = FIXTURES / "breakpoints_synthetic.csv"
ORG_A = "Synthetic organism A (not real)"
ORG_B = "Synthetic organism B (not real)"
GROUP_A = "Synthetic group A (not real)"


def _read(path):
    with Path(path).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _map(tmp_path):
    path = tmp_path / "organism_map.csv"
    path.write_text(f"organism,organism_group\n{ORG_A.upper()},{GROUP_A}\n", encoding="utf-8")
    return path


def _as_csv(tmp_path):
    path = tmp_path / "synthetic.csv"
    with SYNTHETIC_TSV.open(newline="", encoding="utf-8") as src:
        rows = list(csv.reader(src, delimiter="\t"))
    with path.open("w", newline="", encoding="utf-8") as dst:
        csv.writer(dst).writerows(rows)
    return path


def test_header_key_ignores_case_spaces_and_underscores():
    assert header_key(" Resistance_Phenotype ") == "resistance phenotype"
    assert header_key("MEASUREMENT  UNITS") == "measurement units"
    assert header_key("Laboratory_Typing_Method_Version_or_Reagent") == (
        "laboratory typing method version or reagent"
    )


@pytest.mark.parametrize(
    "text, expected",
    [
        ("EUCAST", "EUCAST"),
        ("eucast", "EUCAST"),
        (" Clsi ", "CLSI"),
        ("", ""),
        ("missing", ""),
        ("Not Determined", ""),
        ("not applicable", ""),
        ("not collected", ""),
        ("not provided", ""),
        ("BSAC-synthetic", "BSAC-synthetic"),
    ],
)
def test_import_standard(text, expected):
    assert import_standard(text) == expected


def test_synthetic_tsv_rows(tmp_path):
    out = tmp_path / "records.csv"
    import_ncbi(SYNTHETIC_TSV, out)
    rows = _read(out)
    assert list(rows[0]) == [
        "record_id", "biosample", "bioproject", "organism", "drug", "letter",
        "mic_sign", "mic_value", "standard", "standard_version",
    ]
    assert [r["record_id"] for r in rows] == [
        "SAMNSYN0001|notrealmycin|1",
        "SAMNSYN0001|notrealmycin|2",
        "SAMNSYN0002|fakeacillin|1",
        "SAMNSYN0002|notrealmycin|1",
        "SAMNSYN0003|notrealmycin|1",
        "SAMNSYN0003|fakeacillin|1",
        "SAMNSYN0004|notrealmycin|1",
        "SAMNSYN0006|notrealmycin|1",
    ]
    first = rows[0]
    assert first["drug"] == "notrealmycin"
    assert first["letter"] == "Resistant"
    assert (first["mic_sign"], first["mic_value"]) == ("=", "16")
    assert first["organism"] == ORG_A
    assert first["bioproject"] == "PRJNASYN1"
    assert [r["standard"] for r in rows] == [
        "CLSI", "EUCAST", "EUCAST", "", "", "", "Other standard (synthetic)", "",
    ]
    assert all(r["standard_version"] == "" for r in rows)
    assert rows[5]["mic_sign"] == "=="
    assert rows[4]["mic_sign"] == ""


def test_synthetic_tsv_summary(tmp_path):
    out = tmp_path / "records.csv"
    import_ncbi(SYNTHETIC_TSV, out)
    summary = json.loads((tmp_path / "records.import_summary.json").read_text())
    assert summary["input"]["sha256"] == hashlib.sha256(SYNTHETIC_TSV.read_bytes()).hexdigest()
    assert summary["organism_map"] is None
    assert summary["rows_read"] == 13
    assert summary["rows_written"] == 8
    assert summary["dropped"] == {
        "no measurement": 2,
        "disk diffusion": 1,
        "units mm": 1,
        "units not mg/L": 1,
    }
    assert summary["standards_seen"] == {
        "": 1,
        "CLSI": 1,
        "EUCAST": 1,
        "Not Applicable": 1,
        "Other standard (synthetic)": 1,
        "eucast": 1,
        "missing": 1,
        "not determined": 1,
    }
    assert summary["organisms_seen"] == {
        ORG_A: 6,
        ORG_B: 1,
        "synthetic organism a (NOT REAL)": 1,
    }
    assert "organisms_unmapped" not in summary


def test_synthetic_organism_map(tmp_path):
    out = tmp_path / "records.csv"
    org_map = _map(tmp_path)
    summary = import_ncbi(SYNTHETIC_TSV, out, org_map)
    organisms = [r["organism"] for r in _read(out)]
    assert organisms == [GROUP_A] * 6 + [ORG_B, GROUP_A]
    assert summary["organisms_unmapped"] == {ORG_B: 1}
    assert summary["organism_map"]["sha256"] == hashlib.sha256(org_map.read_bytes()).hexdigest()


def test_synthetic_csv_matches_tsv(tmp_path):
    import_ncbi(SYNTHETIC_TSV, tmp_path / "a.csv")
    import_ncbi(_as_csv(tmp_path), tmp_path / "b.csv")
    assert (tmp_path / "a.csv").read_bytes() == (tmp_path / "b.csv").read_bytes()


def test_synthetic_bom_and_header_variants(tmp_path):
    path = tmp_path / "synthetic_bom.csv"
    path.write_text(
        "﻿BIOSAMPLE,bioproject,ORGANISM,antibiotic,resistance phenotype,"
        "Measurement_Sign,measurement,MEASUREMENT_UNITS,laboratory typing method,"
        "TESTING_STANDARD\n"
        f"SAMNSYN0100,PRJNASYN3,{ORG_A},NotRealMycin,S,<=,0.25,mg/L,MIC,EUCAST\n",
        encoding="utf-8",
    )
    import_ncbi(path, tmp_path / "records.csv")
    (row,) = _read(tmp_path / "records.csv")
    assert row["record_id"] == "SAMNSYN0100|notrealmycin|1"
    assert row["mic_value"] == "0.25"


def test_synthetic_record_ids_stay_unique(tmp_path):
    path = tmp_path / "synthetic_collide.csv"
    head = (
        "BioSample,BioProject,Organism,Antibiotic,Resistance Phenotype,"
        "Measurement Sign,Measurement,Measurement Units,Laboratory Typing Method,"
        "Testing Standard\n"
    )
    path.write_text(
        head
        + f"A|b,PRJNASYN4,{ORG_A},c,S,=,1,mg/L,MIC,\n"
        + f"A,PRJNASYN4,{ORG_A},b|c,S,=,1,mg/L,MIC,\n",
        encoding="utf-8",
    )
    import_ncbi(path, tmp_path / "records.csv")
    ids = [r["record_id"] for r in _read(tmp_path / "records.csv")]
    assert ids == ["A|b|c|1", "A|b|c|2"]


def test_synthetic_missing_columns(tmp_path):
    path = tmp_path / "synthetic_bad.tsv"
    path.write_text("BioSample\tAntibiotic\nSAMNSYN0001\tnotrealmycin\n", encoding="utf-8")
    with pytest.raises(NCBIImportError, match="missing columns: bioproject"):
        import_ncbi(path, tmp_path / "records.csv")


def test_synthetic_organism_map_conflict(tmp_path):
    path = tmp_path / "map.csv"
    path.write_text(
        f"organism,organism_group\n{ORG_A},{GROUP_A}\n{ORG_A.lower()},other group\n",
        encoding="utf-8",
    )
    with pytest.raises(NCBIImportError, match="mapped to both"):
        load_organism_map(path)


def test_synthetic_organism_map_missing_columns(tmp_path):
    path = tmp_path / "map.csv"
    path.write_text("organism,group\nx,y\n", encoding="utf-8")
    with pytest.raises(NCBIImportError, match="organism_group"):
        load_organism_map(path)


def test_synthetic_cli_import_then_run(tmp_path, capsys):
    records = tmp_path / "records.csv"
    code = main([
        "import-ncbi", str(SYNTHETIC_TSV), "--out", str(records),
        "--organism-map", str(_map(tmp_path)),
    ])
    assert code == 0
    line = capsys.readouterr().out
    assert "13 rows read, 8 records written, 5 rows dropped" in line
    assert "1 organisms not in the map" in line

    loaded = load_records(records)
    assert len(loaded) == 8
    assert loaded[0].letter == "R" and loaded[1].letter == "S"

    out = tmp_path / "out"
    code = main(["run", str(records), "--breakpoints", str(BREAKPOINTS), "--out", str(out)])
    assert code == 0
    flags = _read(out / "flags.csv")
    dup = {f["record_id"] for f in flags if f["check"] == "C5_DUPLICATE"}
    assert dup == {"SAMNSYN0001|notrealmycin|1", "SAMNSYN0001|notrealmycin|2"}


@pytest.mark.parametrize("use_map", [False, True])
def test_synthetic_default_sdd_mapping_reproduces_as_i(tmp_path, capsys, use_map):
    records = tmp_path / "records.csv"
    args = ["import-ncbi", str(SYNTHETIC_TSV), "--out", str(records)]
    if use_map:
        args += ["--organism-map", str(_map(tmp_path))]
    assert main(args) == 0

    # The fixture table with a middle_category column: blank on one row, SDD
    # on another, absent in the original.
    lines = BREAKPOINTS.read_text(encoding="utf-8").splitlines()
    marked = [lines[0] + ",middle_category"] + [
        line + ("," if i % 2 else ",SDD") for i, line in enumerate(lines[1:])
    ]
    marked_path = tmp_path / "breakpoints_marked.csv"
    marked_path.write_text("\n".join(marked) + "\n", encoding="utf-8")

    runs = {
        "default": [],
        "as_i": ["--sdd-mapping", "as-i"],
        "marked": ["--sdd-mapping", "as-i"],
    }
    for name, extra in runs.items():
        bp = marked_path if name == "marked" else BREAKPOINTS
        code = main(["run", str(records), "--breakpoints", str(bp),
                     "--out", str(tmp_path / name)] + extra)
        assert code == 0
    for name in ("flags.csv", "bioproject_summary.csv"):
        expected = (tmp_path / "default" / name).read_bytes()
        assert (tmp_path / "as_i" / name).read_bytes() == expected
        assert (tmp_path / "marked" / name).read_bytes() == expected


def test_synthetic_cli_import_error(tmp_path, capsys):
    path = tmp_path / "synthetic_bad.csv"
    path.write_text("BioSample\nSAMNSYN0001\n", encoding="utf-8")
    code = main(["import-ncbi", str(path), "--out", str(tmp_path / "r.csv")])
    assert code == 2
    assert "missing columns" in capsys.readouterr().err
    assert not (tmp_path / "r.csv").exists()
