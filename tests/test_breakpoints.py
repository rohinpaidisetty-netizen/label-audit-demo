from pathlib import Path

import pytest

from label_audit.breakpoints import (
    BreakpointFileError,
    BreakpointRow,
    Interpretation,
    interpret,
    load_breakpoints,
)
from label_audit.mic import parse_mic

FIXTURE = Path(__file__).parent / "fixtures" / "breakpoints_synthetic.csv"
HEADER = "standard,version,organism_group,drug,s_le,r_gt,r_ge,source\n"


@pytest.fixture(scope="module")
def rows():
    loaded = load_breakpoints(FIXTURE)
    return {(r.standard, r.drug): r for r in loaded}


@pytest.fixture
def eucast(rows):
    return rows[("EUCAST", "notrealmycin")]


@pytest.fixture
def eucast_no_i(rows):
    return rows[("EUCAST", "fakeacillin")]


@pytest.fixture
def clsi(rows):
    return rows[("CLSI", "notrealmycin")]


def test_load_fixture(rows):
    assert len(rows) == 3
    assert rows[("EUCAST", "notrealmycin")] == BreakpointRow(
        standard="EUCAST",
        version="synthetic-1",
        organism_group="Synthetic group A (not real)",
        drug="notrealmycin",
        s_le=2.0,
        r_gt=8.0,
        r_ge=None,
        source="synthetic test values - not real",
    )
    clsi = rows[("CLSI", "notrealmycin")]
    assert clsi.r_gt is None
    assert clsi.r_ge == 8.0
    assert all("not real" in r.source for r in rows.values())


def test_load_accepts_str_path():
    assert len(load_breakpoints(str(FIXTURE))) == 3


@pytest.mark.parametrize(
    "mic, expected",
    [("0.5", "S"), ("2", "S"), ("4", "I"), ("8", "I"), ("16", "R")],
)
def test_eucast_boundaries(eucast, mic, expected):
    assert interpret(parse_mic(mic), eucast) == Interpretation(expected)


@pytest.mark.parametrize("mic, expected", [("1", "S"), ("2", "R")])
def test_eucast_no_intermediate_zone(eucast_no_i, mic, expected):
    assert interpret(parse_mic(mic), eucast_no_i) == Interpretation(expected)


@pytest.mark.parametrize(
    "mic, expected",
    [("0.5", "S"), ("2", "S"), ("4", "I"), ("8", "R"), ("16", "R")],
)
def test_clsi_boundaries(clsi, mic, expected):
    assert interpret(parse_mic(mic), clsi) == Interpretation(expected)


@pytest.mark.parametrize(
    "mic, expected",
    [
        ("<4", "S"),
        ("<=2", "S"),
        ("<=0.25", "S"),
        ("<2", "S"),
        (">8", "R"),
        (">=16", "R"),
        (">16/4", "R"),
    ],
)
def test_eucast_censored_decidable(eucast, mic, expected):
    assert interpret(parse_mic(mic), eucast) == Interpretation(expected)


@pytest.mark.parametrize(
    "mic, expected",
    [("<4", "S"), ("<=2", "S"), (">4", "R"), (">=8", "R"), (">8", "R")],
)
def test_clsi_censored_decidable(clsi, mic, expected):
    assert interpret(parse_mic(mic), clsi) == Interpretation(expected)


@pytest.mark.parametrize("mic", ["<=1", "<2", ">1", ">=2"])
def test_eucast_no_i_censored_decidable(eucast_no_i, mic):
    result = interpret(parse_mic(mic), eucast_no_i)
    assert result.category in ("S", "R")


@pytest.mark.parametrize(
    "mic, possible",
    [
        ("<=4", "S or I"),
        ("<8", "S or I"),
        (">4", "I or R"),
        (">=8", "I or R"),
        (">=4", "I or R"),
        ("<=16", "S or I or R"),
        (">2", "I or R"),
        (">=2", "S or I or R"),
    ],
)
def test_eucast_censored_undecidable(eucast, mic, possible):
    result = interpret(parse_mic(mic), eucast)
    assert result.category is None
    assert result.reason == (
        f"MIC {mic!r} could be {possible} under "
        "EUCAST synthetic-1 (s_le=2, r_gt=8)"
    )


@pytest.mark.parametrize("mic", [">=1", "<=2", "<4"])
def test_eucast_no_i_undecidable_skips_i(eucast_no_i, mic):
    result = interpret(parse_mic(mic), eucast_no_i)
    assert result.category is None
    assert "could be S or R under" in result.reason


@pytest.mark.parametrize(
    "mic, possible",
    [
        ("<=4", "S or I"),
        (">=4", "I or R"),
        (">2", "I or R"),
        ("<8", "S or I"),
        ("<=8", "S or I or R"),
    ],
)
def test_clsi_censored_undecidable(clsi, mic, possible):
    result = interpret(parse_mic(mic), clsi)
    assert result.category is None
    assert result.reason == (
        f"MIC {mic!r} could be {possible} under CLSI synthetic-1 (s_le=2, r_ge=8)"
    )


def _write(tmp_path, body, header=HEADER):
    path = tmp_path / "bp.csv"
    path.write_text(header + body, encoding="utf-8")
    return path


EUC = "EUCAST,v1,Group (not real),drugx"
CLS = "CLSI,v1,Group (not real),drugx"


@pytest.mark.parametrize(
    "body, message",
    [
        ("WHO,v1,Group,drugx,2,8,,not real\n", "standard must be EUCAST or CLSI"),
        ("eucast,v1,Group,drugx,2,8,,not real\n", "standard must be EUCAST or CLSI"),
        (f"{EUC},2,,8,not real\n", "EUCAST rows must fill r_gt"),
        (f"{EUC},2,8,8,not real\n", "EUCAST rows must fill r_gt"),
        (f"{EUC},2,,,not real\n", "EUCAST rows must fill r_gt"),
        (f"{CLS},2,8,,not real\n", "CLSI rows must fill r_ge"),
        (f"{CLS},2,8,8,not real\n", "CLSI rows must fill r_ge"),
        (f"{CLS},2,,,not real\n", "CLSI rows must fill r_ge"),
        (f"{EUC},,8,,not real\n", "s_le is empty"),
        (f"{EUC},two,8,,not real\n", "s_le is not a number"),
        (f"{EUC},2,x,,not real\n", "r_gt is not a number"),
        (f"{CLS},2,,x,not real\n", "r_ge is not a number"),
        (f"{EUC},0,8,,not real\n", "s_le must be positive"),
        (f"{EUC},-1,8,,not real\n", "s_le must be positive"),
        (f"{EUC},inf,8,,not real\n", "s_le must be positive"),
        (f"{EUC},16,8,,not real\n", "s_le (16) > r_gt (8)"),
        (f"{CLS},8,,8,not real\n", "s_le (8) >= r_ge (8)"),
        (
            f"{CLS},0.12,,0.125,not real\n",
            "s_le (0.12) and r_ge (0.125) are the same dilution step",
        ),
        (
            f"{EUC},0.06,0.0625,,not real\n",
            "s_le (0.06) and r_gt (0.0625) are the same dilution step",
        ),
        ("EUCAST,,Group,drugx,2,8,,not real\n", "version is empty"),
        ("EUCAST,v1,,drugx,2,8,,not real\n", "organism_group is empty"),
        ("EUCAST,v1,Group,,2,8,,not real\n", "drug is empty"),
        (f"{EUC},2,8,,not real,extra\n", "too many fields"),
        (f"{EUC},2,8\n", "too few fields"),
    ],
)
def test_loader_row_errors(tmp_path, body, message):
    path = _write(tmp_path, body)
    with pytest.raises(BreakpointFileError) as exc:
        load_breakpoints(path)
    text = str(exc.value)
    assert f"{path}:2:" in text
    assert message in text


def test_loader_error_reports_later_line(tmp_path):
    path = _write(tmp_path, f"{EUC},2,8,,not real\n{CLS},2,8,,not real\n")
    with pytest.raises(BreakpointFileError, match=r":3: CLSI rows"):
        load_breakpoints(path)


def test_loader_duplicate_row(tmp_path):
    path = _write(tmp_path, f"{EUC},2,8,,not real\n{EUC},1,4,,not real\n")
    with pytest.raises(BreakpointFileError) as exc:
        load_breakpoints(path)
    assert f"{path}:3: duplicate of line 2" in str(exc.value)


def test_loader_same_drug_other_standard_is_not_duplicate(tmp_path):
    path = _write(tmp_path, f"{EUC},2,8,,not real\n{CLS},2,,8,not real\n")
    assert len(load_breakpoints(path)) == 2


def test_loader_missing_file(tmp_path):
    path = tmp_path / "nope.csv"
    with pytest.raises(BreakpointFileError, match="cannot open"):
        load_breakpoints(path)


def test_loader_empty_file(tmp_path):
    path = _write(tmp_path, "", header="")
    with pytest.raises(BreakpointFileError, match="file is empty"):
        load_breakpoints(path)


def test_loader_header_only(tmp_path):
    path = _write(tmp_path, "")
    with pytest.raises(BreakpointFileError, match="no breakpoint rows"):
        load_breakpoints(path)


def test_loader_missing_columns(tmp_path):
    header = "standard,version,organism_group,drug,s_le,r_gt,source\n"
    path = _write(tmp_path, "EUCAST,v1,G,d,2,8,not real\n", header=header)
    with pytest.raises(BreakpointFileError, match="missing columns: r_ge"):
        load_breakpoints(path)


def _row(standard, s_le, r, drug="snapmycin"):
    return BreakpointRow(
        standard=standard,
        version="synthetic-1",
        organism_group="Synthetic group B (not real)",
        drug=drug,
        s_le=s_le,
        r_gt=r if standard == "EUCAST" else None,
        r_ge=r if standard == "CLSI" else None,
        source="synthetic test values - not real",
    )


SNAP_CASES = [
    ("0.06", "S"),
    ("0.0625", "S"),
    ("0.12", "I"),
    ("0.125", "I"),
    ("0.25", "R"),
]


@pytest.mark.parametrize("mic, expected", SNAP_CASES)
def test_rounded_dilution_steps_match(mic, expected):
    row = _row("EUCAST", 0.06, 0.125)
    assert interpret(parse_mic(mic), row) == Interpretation(expected)


@pytest.mark.parametrize("mic, expected", SNAP_CASES)
def test_rounded_breakpoints_match(mic, expected):
    written_other_way = _row("EUCAST", 0.0625, 0.12)
    assert interpret(parse_mic(mic), written_other_way) == Interpretation(expected)


@pytest.mark.parametrize("mic, expected", [("1.5", "S"), ("3", "R")])
def test_strip_readings_round_up(mic, expected):
    row = _row("EUCAST", 2, 2)
    assert interpret(parse_mic(mic), row) == Interpretation(expected)


def test_snapping_keeps_parsed_value_and_raw():
    mic = parse_mic("0.06")
    interpret(mic, _row("EUCAST", 0.06, 0.125))
    assert mic.value == 0.06
    assert mic.raw == "0.06"


@pytest.mark.parametrize(
    "mic, expected",
    [("<0.125", "S"), ("<0.12", "S"), ("<=0.06", "S"), (">0.12", "R"), (">0.125", "R")],
)
def test_bounds_use_snapped_value(mic, expected):
    row = _row("EUCAST", 0.06, 0.125)
    assert interpret(parse_mic(mic), row) == Interpretation(expected)


@pytest.mark.parametrize("mic, possible", [("<=0.12", "S or I"), (">0.06", "I or R")])
def test_bounds_use_snapped_value_undecidable(mic, possible):
    result = interpret(parse_mic(mic), _row("EUCAST", 0.06, 0.125))
    assert result.category is None
    assert f"could be {possible} under" in result.reason


def test_snapped_clsi():
    row = _row("CLSI", 0.06, 0.25)
    assert interpret(parse_mic("0.0625"), row) == Interpretation("S")
    assert interpret(parse_mic("0.12"), row) == Interpretation("I")
    assert interpret(parse_mic("0.25"), row) == Interpretation("R")


@pytest.mark.parametrize(
    "mic, possible",
    [
        ("4", {"I"}),
        ("16", {"R"}),
        (">=4", {"I", "R"}),
        ("<=4", {"S", "I"}),
        ("<=16", {"S", "I", "R"}),
    ],
)
def test_possible_categories(eucast, mic, possible):
    assert interpret(parse_mic(mic), eucast).possible == frozenset(possible)


def test_possible_skips_missing_i_zone(eucast_no_i):
    assert interpret(parse_mic(">=1"), eucast_no_i).possible == frozenset({"S", "R"})


def test_decided_interpretation_fills_possible():
    assert Interpretation("S").possible == frozenset({"S"})
    assert Interpretation("S") == Interpretation("S", None, frozenset({"S"}))
    assert Interpretation(None).possible == frozenset()


MIDDLE_HEADER = HEADER.rstrip("\n") + ",middle_category\n"
SYN = "Synthetic group A (not real),notrealmycin,2,,8,synthetic test values - not real"


def test_middle_category_defaults_to_i_without_column(rows):
    assert {r.middle_category for r in rows.values()} == {"I"}


@pytest.mark.parametrize(
    "cell, expected",
    [("", "I"), ("  ", "I"), ("I", "I"), ("i", "I"), ("SDD", "SDD"), ("sdd", "SDD"),
     (" Sdd ", "SDD")],
)
def test_middle_category_values(tmp_path, cell, expected):
    path = tmp_path / "bp.csv"
    path.write_text(MIDDLE_HEADER + f"CLSI,synthetic-1,{SYN},{cell}\n", encoding="utf-8")
    assert load_breakpoints(path)[0].middle_category == expected


@pytest.mark.parametrize("cell", ["R", "S", "SD", "intermediate"])
def test_middle_category_rejects_other_values(tmp_path, cell):
    path = tmp_path / "bp.csv"
    path.write_text(MIDDLE_HEADER + f"CLSI,synthetic-1,{SYN},{cell}\n", encoding="utf-8")
    with pytest.raises(BreakpointFileError, match=r"bp\.csv:2: middle_category"):
        load_breakpoints(path)


def test_middle_category_does_not_change_interpretation(tmp_path):
    path = tmp_path / "bp.csv"
    path.write_text(MIDDLE_HEADER + f"CLSI,synthetic-1,{SYN},SDD\n", encoding="utf-8")
    row = load_breakpoints(path)[0]
    assert interpret(parse_mic("4"), row).category == "I"
