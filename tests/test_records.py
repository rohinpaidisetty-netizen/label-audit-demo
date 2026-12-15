import pytest

from label_audit.mic import MIC
from label_audit.records import (
    RecordFileError,
    is_sdd_letter,
    letter_not_defined,
    load_records,
    normalise_letter,
    normalise_standard,
)

BASE = "record_id,biosample,bioproject,organism,drug,letter"


def _write(tmp_path, text):
    path = tmp_path / "records.csv"
    path.write_text(text, encoding="utf-8")
    return path


@pytest.mark.parametrize(
    "text, expected",
    [
        ("S", "S"),
        ("s", "S"),
        ("susceptible", "S"),
        (" Susceptible ", "S"),
        ("I", "I"),
        ("intermediate", "I"),
        ("susceptible increased exposure", "I"),
        ("Susceptible, increased exposure", "I"),
        ("susceptible-increased exposure", "I"),
        ("SDD", "I"),
        ("susceptible-dose dependent", "I"),
        ("Susceptible dose dependent", "I"),
        ("susceptible-dose-dependent", "I"),
        ("R", "R"),
        ("resistant", "R"),
        ("NS", "NS"),
        ("nonsusceptible", "NS"),
        ("non-susceptible", "NS"),
        ("not defined", None),
        ("", None),
        ("SR", None),
        (None, None),
    ],
)
def test_normalise_letter(text, expected):
    assert normalise_letter(text) == expected


@pytest.mark.parametrize(
    "text, expected",
    [("EUCAST", "EUCAST"), ("eucast", "EUCAST"), (" CLSI ", "CLSI"), ("", ""), ("NARMS", "NARMS")],
)
def test_normalise_standard(text, expected):
    assert normalise_standard(text) == expected


@pytest.mark.parametrize(
    "text, expected",
    [("not defined", True), (" Not Defined ", True), ("not-defined", True),
     ("", False), ("S", False), (None, False)],
)
def test_letter_not_defined(text, expected):
    assert letter_not_defined(text) is expected


def test_load_single_mic_column(tmp_path):
    path = _write(
        tmp_path,
        f"{BASE},mic,standard,standard_version\n"
        "r1,SAMN0001,PRJNA0001,Synthetic group A (not real),notrealmycin,"
        "resistant,>=16,eucast,synthetic-1\n"
        "r2,SAMN0002,PRJNA0001,Synthetic group A (not real),notrealmycin,"
        "S,,,\n"
        "r3,SAMN0003,PRJNA0001,Synthetic group A (not real),notrealmycin,"
        "S,abc,,\n",
    )
    r1, r2, r3 = load_records(path)
    assert r1.letter == "R"
    assert r1.letter_raw == "resistant"
    assert r1.mic == MIC(16.0, ">=", ">=16")
    assert r1.standard == "EUCAST"
    assert r1.standard_version == "synthetic-1"
    assert r2.mic is None and r2.mic_error is None and not r2.has_mic
    assert r2.standard == "" and r2.standard_version == ""
    assert r3.mic is None and "abc" in r3.mic_error and r3.has_mic


def test_load_split_mic_columns(tmp_path):
    path = _write(
        tmp_path,
        f"{BASE},mic_sign,mic_value\n"
        "r1,B1,P1,G,d,S,==,0.5\n"
        "r2,B2,P1,G,d,R,>,16/4\n"
        "r3,B3,P1,G,d,R,,\n"
        "r4,B4,P1,G,d,R,>,\n"
        "r5,B5,P1,G,d,R,~,4\n",
    )
    r1, r2, r3, r4, r5 = load_records(path)
    assert r1.mic == MIC(0.5, "=", "==0.5")
    assert r2.mic == MIC(16.0, ">", ">16/4")
    assert r3.mic is None and not r3.has_mic
    assert r4.mic is None and r4.has_mic and "no value" in r4.mic_error
    assert r5.mic is None and "unknown sign" in r5.mic_error


def test_optional_standard_columns_absent(tmp_path):
    path = _write(tmp_path, f"{BASE},mic\nr1,B,P,G,d,S,1\n")
    (r1,) = load_records(path)
    assert r1.standard == "" and r1.standard_version == ""


@pytest.mark.parametrize(
    "text, message",
    [
        ("", "file is empty"),
        ("record_id,biosample,bioproject,organism,drug,mic\n", "missing columns: letter"),
        (f"{BASE}\nr1,B,P,G,d,S\n", "missing columns: mic, or mic_sign and mic_value"),
        (f"{BASE},mic_sign\nr1,B,P,G,d,S,=\n", "missing columns: mic, or mic_sign"),
        (f"{BASE},mic,mic_value\nr1,B,P,G,d,S,1,1\n", "not both"),
        (f"{BASE},mic\nr1,B,P,G,d,S,1,extra\n", ":2: too many fields"),
        (f"{BASE},mic\nr1,B,P,G,d,S\n", ":2: too few fields"),
        (f"{BASE},mic\n,B,P,G,d,S,1\n", ":2: record_id is empty"),
        (f"{BASE},mic\nr1,B,P,G,d,S,1\nr1,B,P,G,d,S,1\n", ":3: record_id 'r1' already used on line 2"),
    ],
)
def test_load_errors(tmp_path, text, message):
    path = _write(tmp_path, text)
    with pytest.raises(RecordFileError, match=message):
        load_records(path)


def test_load_missing_file(tmp_path):
    with pytest.raises(RecordFileError, match="cannot open"):
        load_records(tmp_path / "nope.csv")


@pytest.mark.parametrize(
    "text, expected",
    [
        ("SDD", True),
        ("sdd", True),
        ("susceptible-dose dependent", True),
        ("Susceptible dose dependent", True),
        ("susceptible-dose-dependent", True),
        ("I", False),
        ("intermediate", False),
        ("susceptible increased exposure", False),
        ("S", False),
        ("", False),
        (None, False),
    ],
)
def test_is_sdd_letter(text, expected):
    assert is_sdd_letter(text) is expected


def test_load_records_marks_sdd(tmp_path):
    path = _write(
        tmp_path,
        BASE + ",mic\n"
        "a,B1,P1,G,notrealmycin,SDD,4\n"
        "b,B2,P1,G,notrealmycin,intermediate,4\n"
        "c,B3,P1,G,notrealmycin,susceptible-dose dependent,4\n",
    )
    recs = load_records(path)
    assert [r.letter for r in recs] == ["I", "I", "I"]
    assert [r.sdd for r in recs] == [True, False, True]
