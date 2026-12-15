"""C7 MIC calibration on synthetic records and invented reference values."""

import pytest

from label_audit.checks import calibration as c7
from label_audit.mic import parse_mic
from label_audit.records import Record

SPECIES = "Synthetic species A (not real)"
DRUG = "testdrug_a"
# Invented reference: mode 0.25 mg/L, ECOFF 1 mg/L.
REF_MODE = 0.25
ECOFF = 1.0


def _reference(species=SPECIES, drug=DRUG, ref_mode=REF_MODE, ecoff=ECOFF):
    ref = c7.Reference(species, drug, ref_mode, ecoff, "invented", "2026-01-01")
    return {(species.casefold(), drug.casefold()): ref}


def _records(mics, group="PRJTEST", species=SPECIES, drug=DRUG, letter="S"):
    out = []
    for i, text in enumerate(mics):
        out.append(
            Record(
                record_id=f"{group}-{drug}-{i}",
                biosample=f"SAM{i}",
                bioproject=group,
                organism=species,
                drug=drug,
                letter_raw=letter,
                letter=letter,
                mic_raw=text,
                mic=parse_mic(text),
                mic_error=None,
                standard="",
                standard_version="",
            )
        )
    return out


def _dist(spec):
    """{value text: count} -> list of MIC strings."""
    return [v for v, n in spec.items() for _ in range(n)]


def _one(mics, min_n=50, reference=None):
    units = c7.summarise(_records(mics), reference or _reference(), min_n)
    assert len(units) == 1
    return units[0]


# Wild-type distribution centred on the reference mode, 100 MICs.
CENTRED = {"0.125": 25, "0.25": 50, "0.5": 25}


def test_on_grid_tolerance():
    assert c7.on_grid(0.25) == 0.25
    assert c7.on_grid(0.06) == 0.0625
    assert c7.on_grid(0.12) == 0.125
    assert c7.on_grid(0.03) == 0.03125
    assert c7.on_grid(0.016) == 0.015625
    assert c7.on_grid(0.008) == 0.0078125
    assert c7.on_grid(1.05) == 1.0
    assert c7.on_grid(0.95) == 1.0
    assert c7.on_grid(0.94) is None
    assert c7.on_grid(1.06) is None
    assert c7.on_grid(1.5) is None
    assert c7.on_grid(3) is None
    assert c7.on_grid(0.19) is None


def test_labels():
    assert c7.label(0.0625) == "0.06"
    assert c7.label(0.03125) == "0.03"
    assert c7.label(0.015625) == "0.016"
    assert c7.label(0.125) == "0.125"
    assert c7.label(16.0) == "16"
    assert c7.label(None) == ""


def test_ok_unit():
    u = _one(_dist(CENTRED))
    assert u.flag == c7.OK
    assert (u.n_mic, u.n_window, u.n_offgrid) == (100, 100, 0)
    assert u.unit_mode == 0.25 and u.shift_log2 == 0
    assert u.global_mode_shift_log2 == 0
    assert u.share_left_censored_above_mode == 0
    assert u.reason == (
        "wild-type mode 0.25 mg/L vs reference 0.25 mg/L (0 dilutions), n = 100"
    )


def test_reason_example_format():
    ref = _reference(ref_mode=0.03125, ecoff=0.25)
    u = _one(_dist({"0.125": 20, "0.25": 44, "0.5": 20}), reference=ref)
    assert u.flag == c7.MODE_SHIFT
    assert u.reason == (
        "mode shifted up: wild-type mode 0.25 mg/L vs reference 0.03 mg/L "
        "(+3 dilutions), n = 84"
    )


@pytest.mark.parametrize("shift", [1, -1])
def test_shift_of_one_dilution_is_ok(shift):
    f = 2.0 ** shift
    mics = _dist({str(0.125 * f): 25, str(0.25 * f): 50, str(0.5 * f): 25})
    u = _one(mics)
    assert u.flag == c7.OK
    assert u.shift_log2 == shift
    assert f"({shift:+d} dilution)" in u.reason


@pytest.mark.parametrize("shift,direction", [(2, "up"), (-2, "down")])
def test_shift_of_two_dilutions_is_mode_shift(shift, direction):
    f = 2.0 ** shift
    mics = _dist({str(0.125 * f): 25, str(0.25 * f): 50, str(0.5 * f): 25})
    u = _one(mics)
    assert u.flag == c7.MODE_SHIFT
    assert u.shift_log2 == shift
    assert u.reason.startswith(f"mode shifted {direction}: ")
    assert f"({shift:+d} dilutions)" in u.reason


def test_bimodal_wild_type_at_reference_is_ok():
    # Wild-type peak at the reference mode, larger resistant peak at 4 x ECOFF.
    mics = _dist({"0.125": 10, "0.25": 30, "0.5": 10, "2": 10, "4": 60})
    u = _one(mics)
    assert u.n_window == 120
    assert u.unit_mode == 0.25
    assert u.flag == c7.OK
    assert u.shift_log2 == 0
    assert u.global_mode_shift_log2 == 4


def test_values_outside_window_are_left_out():
    # ref/8 = 0.03125 and 4 x ECOFF = 4 bound the window.
    mics = _dist(CENTRED) + _dist({"0.016": 7, "8": 9})
    u = _one(mics)
    assert u.n_mic == 116 and u.n_window == 100


def test_tie_goes_to_lower_value():
    # Plateau of equal counts at 0.25 and 0.5: the lower one is the mode.
    u = _one(_dist({"0.25": 40, "0.5": 40, "1": 20}))
    assert u.unit_mode == 0.25


def test_global_mode_tie_goes_to_lower_value():
    from collections import Counter

    assert c7.global_mode(Counter({0.5: 10, 2.0: 10, 1.0: 3})) == 0.5


def test_small_peak_below_share_is_skipped():
    # 0.0625 is a local maximum but holds under 20 percent; the next peak wins.
    mics = _dist({"0.0625": 10, "0.125": 5, "0.25": 50, "0.5": 35})
    u = _one(mics)
    assert u.unit_mode == 0.25


def test_fallback_to_global_mode_when_no_peak_qualifies():
    from collections import Counter

    counts = Counter({0.25: 19, 0.5: 18, 1.0: 17, 2.0: 16, 4.0: 15, 8.0: 15})
    # 0.25 is a local maximum but holds 19/100 < 20 percent; none qualifies.
    assert c7.wild_type_mode(counts) == 0.25 == c7.global_mode(counts)
    counts = Counter({0.25: 15, 0.5: 19, 1.0: 15, 2.0: 19, 4.0: 16, 8.0: 16})
    assert c7.wild_type_mode(counts) == 0.5


def test_offgrid_values_are_counted_and_excluded():
    # 0.375 sits between steps; without exclusion it would snap and shift the mode.
    mics = _dist(CENTRED) + ["0.375"] * 80 + ["1.5"] * 3
    u = _one(mics)
    assert u.n_offgrid == 83
    assert u.n_window == 100
    assert u.n_mic == 183
    assert u.unit_mode == 0.25


@pytest.mark.parametrize("sign", ["<", "<="])
def test_left_censored_above_mode_gives_truncated_range(sign):
    mics = _dist(CENTRED) + [f"{sign}1"] * 100
    u = _one(mics)
    assert u.share_left_censored_above_mode == 0.5
    assert u.flag == c7.TRUNCATED_RANGE
    assert u.n_window == 100


@pytest.mark.parametrize("sign", ["<", "<=", ">", ">="])
def test_censored_values_never_enter_the_window(sign):
    u = _one(_dist(CENTRED) + [f"{sign}0.25"] * 30)
    assert u.n_window == 100 and u.n_mic == 130


def test_left_censored_at_or_below_mode_does_not_count():
    u = _one(_dist(CENTRED) + ["<=0.25"] * 100 + ["<0.125"] * 50)
    assert u.share_left_censored_above_mode == 0
    assert u.flag == c7.OK


def test_truncated_takes_precedence_over_insufficient():
    u = _one(["0.25"] * 5 + ["<=2"] * 5)
    assert u.flag == c7.TRUNCATED_RANGE


def test_insufficient():
    u = _one(_dist({"0.25": 30, "0.5": 19}))
    assert u.n_window == 49
    assert u.flag == c7.INSUFFICIENT
    assert u.reason == "49 MICs in the wild-type window, below the minimum 50"
    assert _one(_dist({"0.25": 30, "0.5": 19}), min_n=49).flag == c7.OK


def test_insufficient_with_empty_window():
    u = _one(["16"] * 60)
    assert u.n_window == 0 and u.unit_mode is None and u.shift_log2 is None
    assert u.flag == c7.INSUFFICIENT
    assert u.as_row()[6] == "" and u.as_row()[9] == ""


def test_no_reference_row():
    units = c7.summarise(_records(_dist(CENTRED), drug="testdrug_b"), _reference())
    (u,) = units
    assert u.flag == c7.NO_REFERENCE
    assert u.n_mic == 100 and u.unit_mode is None and u.ref_mode is None
    assert u.reason == f"no reference row for {SPECIES} / testdrug_b, n_mic = 100"


def test_units_split_by_group_species_and_drug():
    recs = (
        _records(_dist(CENTRED), group="PRJ1")
        + _records(_dist(CENTRED), group="PRJ2")
        + _records(_dist(CENTRED), group="PRJ1", species="Synthetic species B")
        + _records(_dist(CENTRED), group="PRJ1", drug="TESTDRUG_A")
    )
    units = c7.summarise(recs, _reference())
    keys = [(u.group, u.species, u.n_mic) for u in units]
    assert keys == [
        ("PRJ1", SPECIES, 200),
        ("PRJ1", "Synthetic species B", 100),
        ("PRJ2", SPECIES, 100),
    ]
    assert [u.flag for u in units] == [c7.OK, c7.NO_REFERENCE, c7.OK]


def test_letters_are_never_read():
    mics = _dist(CENTRED) + ["2"] * 30
    a = c7.summarise(_records(mics, letter="S"), _reference())
    b = c7.summarise(_records(mics, letter="R"), _reference())
    assert [u.as_row() for u in a] == [u.as_row() for u in b]


def test_records_without_mic_are_not_counted():
    recs = _records(_dist(CENTRED))
    blank = Record(
        "x", "SAMX", "PRJTEST", SPECIES, DRUG, "S", "S", "", None, None, "", ""
    )
    (u,) = c7.summarise(recs + [blank], _reference())
    assert u.n_mic == 100


def test_flag_counts_list_every_flag():
    assert c7.flag_counts([]) == {f: 0 for f in c7.FLAGS}


def test_module_reads_no_letters_or_breakpoints():
    import ast
    import inspect

    tree = ast.parse(inspect.getsource(c7))
    imported = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            imported.add(node.module)
        elif isinstance(node, ast.Import):
            imported.update(a.name for a in node.names)
    assert not any("breakpoints" in m or "common" in m for m in imported)
    attrs = {n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)}
    assert not attrs & {"letter", "letter_raw", "sdd", "standard", "standard_version"}


# Reference loader


REF_HEADER = "species,drug,ref_mode_mg_l,ecoff_mg_l,source,accessed\n"


def _write(tmp_path, text):
    path = tmp_path / "reference.csv"
    path.write_text(text, encoding="utf-8")
    return path


def test_load_reference(tmp_path):
    path = _write(
        tmp_path,
        REF_HEADER
        + f"{SPECIES},testdrug_a,0.06,0.25,invented values,2026-01-01\n"
        + f"{SPECIES},testdrug_b,1,4,invented values,2026-01-01\n",
    )
    table = c7.load_mic_reference(path)
    ref = table[(SPECIES.casefold(), "testdrug_a")]
    assert ref.ref_mode == 0.0625 and ref.ecoff == 0.25
    assert c7.reference_sources(table) == [
        {"source": "invented values", "accessed": "2026-01-01"}
    ]


@pytest.mark.parametrize(
    "body,message",
    [
        ("", "file is empty"),
        ("species,drug,ref_mode_mg_l\n", "missing columns: ecoff_mg_l, source, accessed"),
        (REF_HEADER + "sp,testdrug_a,abc,1,x,y\n", "is not a number"),
        (REF_HEADER + "sp,testdrug_a,0,1,x,y\n", "must be positive"),
        (REF_HEADER + "sp,testdrug_a,1.5,4,x,y\n", "not a doubling-dilution step"),
        (REF_HEADER + "sp,testdrug_a,2,1,x,y\n", "ecoff_mg_l is below ref_mode_mg_l"),
        (REF_HEADER + "sp,testdrug_a,1,2,x,y\nSP,TESTDRUG_A,1,2,x,y\n", "already given"),
        (REF_HEADER + "sp,testdrug_a,1,2,x\n", "too few fields"),
        (REF_HEADER + "sp,testdrug_a,1,2,x,y,z\n", "too many fields"),
        (REF_HEADER + ",testdrug_a,1,2,x,y\n", "must not be empty"),
    ],
)
def test_reference_errors(tmp_path, body, message):
    with pytest.raises(c7.MICReferenceError, match=message):
        c7.load_mic_reference(_write(tmp_path, body))


def test_reference_missing_file(tmp_path):
    with pytest.raises(c7.MICReferenceError, match="cannot open"):
        c7.load_mic_reference(tmp_path / "nope.csv")
