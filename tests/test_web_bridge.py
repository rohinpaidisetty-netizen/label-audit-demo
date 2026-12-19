"""The web page's Python glue, run here in CPython on the made-up example."""

import csv
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
WEB = ROOT / "web"
sys.path.insert(0, str(WEB))

import bridge  # noqa: E402


@pytest.fixture(scope="module")
def example(tmp_path_factory):
    out = tmp_path_factory.mktemp("web_out")
    data = json.loads(bridge.analyse(str(WEB / "example_records.csv"),
                                     str(WEB / "breakpoints_eucast.csv"), str(out),
                                     public_model_path=str(WEB / "public_model.json"),
                                     genotypes_path=str(WEB / "example_genotypes.csv")))
    return data, out


def test_example_fires_every_check(example):
    data, _ = example
    assert data["input_format"] == "records"
    assert data["n_records"] == 340
    fired = {c["code"] for c in data["checks"] if c["rows"] > 0}
    assert fired == {"C1_LETTER_MIC", "C2_NO_EDITION", "C3_OLD_EDITION",
                     "C4_SWAP", "C5_DUPLICATE", "C6_FORMAT", "AI_UNUSUAL",
                     "G1_GENE_CONFLICT"}


def test_clean_lab_has_no_flags(example):
    data, _ = example
    west = [lab for lab in data["labs"] if lab["bioproject"] == "Demo Lab West"]
    assert west and west[0]["n_flagged"] == 0


def test_swap_grid_is_mirrored(example):
    data, _ = example
    (north,) = data["swaps"]
    assert north["bioproject"] == "Demo Lab North"
    assert north["drug"] == "ceftazidime"
    assert north["cells"]["R"]["S"] == 16 and north["cells"]["S"]["R"] == 8
    assert north["agreement"] == 0 and north["swapped_agreement"] == 1


def test_time_machine_shows_ciprofloxacin_change(example):
    data, _ = example
    cipro = next(t for t in data["time_machine"]
                 if t["organism"] == "Escherichia coli" and t["drug"] == "ciprofloxacin")
    by_version = {e["version"]: e for e in cipro["by_edition"]}
    # MIC 0.5 was S up to EUCAST 6.0 and is I from 7.1 on.
    assert by_version["6.0"]["S"] - by_version["7.1"]["S"] == 3
    assert cipro["moved"] >= 3


def test_explain_shows_which_editions_fit(example):
    data, _ = example
    old = next(f for f in data["flags"] if f["check"] == "C3_OLD_EDITION"
               and f["drug"] == "ciprofloxacin")
    detail = json.loads(bridge.explain(old["record_id"]))
    fits = {e["version"]: e["fits"] for e in detail["editions"]}
    assert fits["6.0"] is True and fits["16.1"] is False
    assert detail["mic_low"] == detail["mic_high"] == 0.5


def test_open_ended_mic_is_valid_json(example):
    data, _ = example
    swap_flag = next(f for f in data["flags"] if f["mic"] == ">32")
    detail = json.loads(bridge.explain(swap_flag["record_id"]))
    assert detail["mic_high"] is None and detail["mic_low"] == 64


def test_downloads_written(example):
    data, out = example
    for name in ("flags.csv", "report.html", "labels_checked.csv", "run_record.json",
                 "ai_flags.csv"):
        assert name in data["downloads"] and (out / name).exists()
    header = (out / "labels_checked.csv").read_text().splitlines()[0]
    assert header.endswith("implied_letter,status,ai_letter,ai_p_submitted,flags")


def test_ncbi_export_is_imported(tmp_path):
    src = ROOT / "tests" / "fixtures" / "ncbi_antibiogram_synthetic.tsv"
    data = json.loads(bridge.analyse(str(src), str(WEB / "breakpoints_eucast.csv"),
                                     str(tmp_path)))
    assert data["input_format"] == "ncbi"
    assert data["import_summary"]["rows_read"] > 0
    assert "records.csv" in data["downloads"]


def test_stress_test_catches_planted_errors(tmp_path):
    # analyse() sets the state stress_test() works on, so run it here.
    bridge.analyse(str(WEB / "example_records.csv"), str(WEB / "breakpoints_eucast.csv"),
                   str(tmp_path))
    data = json.loads(bridge.stress_test(0.2, 1))
    rows = {r["kind"]: r for r in data["rows"]}
    assert rows["swapped_lab"]["planted"] >= 20
    assert rows["swapped_lab"]["caught"] == rows["swapped_lab"]["planted"]
    assert "C4_SWAP" in rows["swapped_lab"]["checks"]
    assert data["false_flags"] == 0
    # The randomly reversed lab is never named.
    assert "bioproject" not in data["swapped_lab"]
    assert "Demo Lab" not in json.dumps(data)


def test_ai_finds_the_reversed_lab_without_breakpoints(example):
    data, _ = example
    ai_flags = [f for f in data["flags"] if f["check"] == "AI_UNUSUAL"]
    north = {f["record_id"] for f in ai_flags
             if f["bioproject"] == "Demo Lab North" and f["drug"] == "ceftazidime"}
    assert len(north) == 24
    groups = {(g["organism"], g["drug"]): g for g in data["ai"]["groups"]}
    assert groups[("Klebsiella pneumoniae", "ceftazidime")]["status"] == "learned"
    # Groups with too few labs in the file fall back to the public model.
    assert any(g["status"] == "public model" for g in data["ai"]["groups"])
    agree = data["ai"]["agreement"]
    assert agree["both"] >= 24


def test_explain_includes_the_learned_curve(example):
    data, _ = example
    f = next(f for f in data["flags"] if f["check"] == "AI_UNUSUAL"
             and f["bioproject"] == "Demo Lab North")
    detail = json.loads(bridge.explain(f["record_id"]))
    curve = detail["ai"]["curve"]
    assert curve["source"] == "file" and curve["trained_labs"] >= 3
    probs = [p["S"] + p["I"] + p["R"] for p in curve["points"]]
    assert all(abs(x - 1) < 1e-9 for x in probs)
    # P(S) falls as the MIC rises.
    s = [p["S"] for p in curve["points"]]
    assert s[0] > s[-1]


def test_public_model_has_no_data_rows():
    model = json.loads((WEB / "public_model.json").read_text())
    assert model["models"] and model["source"]["labs"] > 100
    for m in model["models"]:
        assert set(m) == {"standard", "organism", "drug", "not_s", "r", "n", "labs",
                          "thresholds"}


def test_antibiogram_moves_when_letters_are_fixed(example):
    data, _ = example
    rows = {(r["organism"], r["drug"]): r for r in data["impact"]["antibiogram"]}
    cef = rows[("Klebsiella pneumoniae", "ceftazidime")]
    # Demo Lab North reversed 16 S and 8 R: re-deriving its letters raises percent S.
    assert cef["rederived"]["s"] - cef["submitted"]["s"] == 8
    assert cef["changed"] == 24
    for key in ("submitted", "rederived", "flags_dropped"):
        lo, hi = cef[key]["ci"]
        assert lo <= cef[key]["pct"] <= hi


def test_simulator_and_versions(example):
    data, _ = example
    sim = data["impact"]["simulator"]
    assert sim and all(m["lo"] <= m["hi"] for s in sim for m in s["mics"])
    assert [v["version"] for v in data["impact"]["versions"]][-1] == "16.1"


def test_harmonize_relabels_from_the_mic(tmp_path):
    bridge.analyse(str(WEB / "example_records.csv"), str(WEB / "breakpoints_eucast.csv"),
                   str(tmp_path))
    out = json.loads(bridge.harmonize("16.1", False))
    rows = list(csv.DictReader((tmp_path / out["name"]).open()))
    north = [r for r in rows if r["bioproject"] == "Demo Lab North" and r["drug"] == "ceftazidime"]
    assert len(north) == 24 and all(r["changed"] == "yes" for r in north)
    east = [r for r in rows if r["record_id"].startswith("DEMO-E-001")]
    assert east[0]["harmonized_letter"] == "I"   # ciprofloxacin MIC 0.5 under 16.1


def _with_genotypes(tmp_path):
    # explain() reads the state of the last analyse(), so run it here.
    return json.loads(bridge.analyse(str(WEB / "example_records.csv"),
                                     str(WEB / "breakpoints_eucast.csv"), str(tmp_path),
                                     genotypes_path=str(WEB / "example_genotypes.csv")))


def test_genome_sides_with_the_mic_for_the_reversed_lab(tmp_path):
    data = _with_genotypes(tmp_path)
    g = data["genome"]
    north = next(lab for lab in g["labs"] if lab["bioproject"] == "Demo Lab North")
    assert north["conflicts"] == 8          # 8 resistant MICs submitted as S, each with a gene
    clean = [lab for lab in g["labs"] if lab["bioproject"] in
             ("Demo Lab Central", "Demo Lab Coast", "Demo Lab Hill", "Demo Lab Lake")]
    assert clean and all(lab["conflicts"] == 0 for lab in clean)
    detail = json.loads(bridge.explain("DEMO-N-020|ceftazidime|1"))
    assert detail["genome"]["verdict"] == "supports_mic"


def test_genome_can_side_with_the_letter(tmp_path):
    _with_genotypes(tmp_path)
    detail = json.loads(bridge.explain("DEMO-S-009|meropenem|1"))
    # KPC gene, MIC 0.5 (S), letter R: the gene agrees with the letter.
    assert detail["genome"]["genes"] == ["blaKPC-2"]
    assert detail["genome"]["verdict"] == "supports_letter"
    assert detail["genome"]["conflict"] is False


def test_no_genotype_file_means_no_genome_section(tmp_path):
    data = json.loads(bridge.analyse(str(WEB / "example_records.csv"),
                                     str(WEB / "breakpoints_eucast.csv"), str(tmp_path)))
    assert data["genome"] is None
    assert all(f["check"] != "G1_GENE_CONFLICT" for f in data["flags"])


def _analyse(path, tmp_path, name):
    return bridge.analyse(str(path), str(WEB / "breakpoints_eucast.csv"), str(tmp_path / "out"),
                          names={"input": name})


def test_wrong_file_gets_a_plain_message(tmp_path):
    path = tmp_path / "upload.csv"
    path.write_text("name,value\nfoo,bar\n", encoding="utf-8")
    with pytest.raises(bridge.FileFormatError) as caught:
        _analyse(path, tmp_path, "junk.csv")
    text = str(caught.value)
    assert text.startswith("junk.csv isn't an NCBI antibiogram table or a label-audit records file")
    assert "README" in text and "missing" not in text
    assert str(tmp_path) not in text


def test_records_file_with_columns_missing_names_them(tmp_path):
    path = tmp_path / "upload.csv"
    path.write_text("record_id,biosample,bioproject,organism,drug\nX1,X1,P,Klebsiella pneumoniae,meropenem\n",
                    encoding="utf-8")
    with pytest.raises(bridge.FileFormatError, match="This one is missing letter and mic."):
        _analyse(path, tmp_path, "mine.csv")
