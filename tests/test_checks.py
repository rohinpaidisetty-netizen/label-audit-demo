"""Check tests. All breakpoint values and records here are synthetic, not real."""

import pytest

from label_audit.breakpoints import BreakpointRow
from label_audit.checks import duplicate, letter_mic, no_edition, old_edition
from label_audit.checks import record_format, run_all, swap
from label_audit.checks.common import Table, letters_match, version_key
from label_audit.mic import MICParseError, parse_mic
from label_audit.records import Record, normalise_letter, normalise_standard

GROUP = "Synthetic group A (not real)"
DRUG = "notrealmycin"


def _bp(version, s_le, r_gt, drug=DRUG, group=GROUP):
    return BreakpointRow(
        standard="EUCAST",
        version=version,
        organism_group=group,
        drug=drug,
        s_le=s_le,
        r_gt=r_gt,
        r_ge=None,
        source="synthetic test values - not real",
    )


# synthetic-2 is the newest edition and is stricter than synthetic-1.
TABLE = Table([_bp("synthetic-2", 1, 4), _bp("synthetic-1", 2, 8)])

_counter = iter(range(1, 10**6))


def rec(letter="S", mic="0.5", standard="", version="", drug=DRUG,
        organism=GROUP, bioproject="PRJSYN1", biosample=None, record_id=None):
    n = next(_counter)
    try:
        parsed, error = (parse_mic(mic), None) if mic else (None, None)
    except MICParseError as exc:
        parsed, error = None, str(exc)
    return Record(
        record_id=record_id or f"r{n}",
        biosample=f"SAMSYN{n}" if biosample is None else biosample,
        bioproject=bioproject,
        organism=organism,
        drug=drug,
        letter_raw=letter,
        letter=normalise_letter(letter),
        mic_raw=mic,
        mic=parsed,
        mic_error=error,
        standard=normalise_standard(standard),
        standard_version=version,
    )


def test_version_key_is_natural():
    assert version_key("15.0") > version_key("9.0")
    assert [r.version for r in TABLE.editions("EUCAST", DRUG, GROUP)] == [
        "synthetic-1",
        "synthetic-2",
    ]


def test_table_lookup_ignores_case():
    assert len(TABLE.editions("EUCAST", "NotRealMycin", GROUP.upper())) == 2
    assert TABLE.editions("EUCAST", DRUG, "Synthetic group B (not real)") == []


@pytest.mark.parametrize(
    "submitted, implied, expected",
    [("S", "S", True), ("S", "R", False), ("NS", "I", True), ("NS", "R", True),
     ("NS", "S", False), ("I", "I", True)],
)
def test_letters_match(submitted, implied, expected):
    assert letters_match(submitted, implied) is expected


# C1 LETTER_MIC

def test_c1_fires_on_wrong_letter():
    r = rec("S", "16", "EUCAST", "synthetic-2")
    (f,) = letter_mic.check([r], TABLE)
    assert f.check == "C1_LETTER_MIC"
    assert (f.implied_letter, f.standard, f.version) == ("R", "EUCAST", "synthetic-2")
    assert f.record_id == r.record_id and f.mic == "16" and f.submitted_letter == "S"
    assert f.reason == "EUCAST synthetic-2 reads MIC '16' as R, submitted 'S'"


@pytest.mark.parametrize(
    "letter, mic, standard, version",
    [
        ("R", "16", "EUCAST", "synthetic-2"),
        ("resistant", "16", "EUCAST", "synthetic-2"),
        ("NS", "16", "EUCAST", "synthetic-2"),
        ("NS", "2", "EUCAST", "synthetic-2"),
        ("S", "<=4", "EUCAST", "synthetic-2"),  # undecidable
        ("S", "16", "EUCAST", ""),  # no version named
        ("S", "16", "EUCAST", "synthetic-9"),  # version not in table
        ("S", "16", "", ""),  # no standard named
    ],
)
def test_c1_quiet(letter, mic, standard, version):
    assert letter_mic.check([rec(letter, mic, standard, version)], TABLE) == []


# C2 NO_EDITION

def test_c2_fires_when_no_edition_fits():
    (f,) = no_edition.check([rec("S", "16")], TABLE)
    assert f.check == "C2_NO_EDITION"
    assert (f.implied_letter, f.standard, f.version) == ("R", "EUCAST", "synthetic-1;synthetic-2")


def test_c2_lists_each_edition():
    (f,) = no_edition.check([rec("R", "4")], TABLE)
    assert f.implied_letter == "I"
    assert "synthetic-1 gives I, synthetic-2 gives I" in f.reason


def test_c2_uses_named_standard():
    (f,) = no_edition.check([rec("S", "16", "EUCAST", "synthetic-2")], TABLE)
    assert f.standard == "EUCAST"


@pytest.mark.parametrize(
    "letter, mic",
    [
        ("S", "2"),  # synthetic-1 gives S
        ("I", "2"),  # synthetic-2 gives I
        ("S", "0.5"),
        ("NS", "16"),
        ("S", "<=4"),  # S or I in both editions
        ("NS", ">=4"),  # I or R in both editions
        ("R", "<=16"),  # any letter is possible in synthetic-1
    ],
)
def test_c2_quiet(letter, mic):
    assert no_edition.check([rec(letter, mic)], TABLE) == []


# Censored MICs: a letter outside the possible set is wrong even when the
# MIC is not decidable. ">=4" is I or R and "<=4" is S or I in both editions.

@pytest.mark.parametrize(
    "letter, mic, implied", [("S", ">=4", "I/R"), ("R", "<=4", "S/I")]
)
def test_c1_flags_letter_outside_possible_set(letter, mic, implied):
    (f,) = letter_mic.check([rec(letter, mic, "EUCAST", "synthetic-1")], TABLE)
    assert f.implied_letter == implied
    assert f.reason == (
        f"EUCAST synthetic-1 can only read MIC {mic!r} as "
        f"{implied.replace('/', ' or ')}, submitted {letter!r}"
    )


@pytest.mark.parametrize(
    "letter, mic, implied", [("S", ">=4", "I/R"), ("R", "<=4", "S/I")]
)
def test_c2_flags_letter_outside_possible_set(letter, mic, implied):
    (f,) = no_edition.check([rec(letter, mic)], TABLE)
    assert f.implied_letter == implied
    assert f.version == "synthetic-1;synthetic-2"
    assert f"synthetic-1 gives {implied}, synthetic-2 gives {implied}" in f.reason


@pytest.mark.parametrize("letter, mic", [("S", "<=4"), ("NS", ">=4")])
def test_c1_quiet_inside_possible_set(letter, mic):
    assert letter_mic.check([rec(letter, mic, "EUCAST", "synthetic-1")], TABLE) == []


@pytest.mark.parametrize("letter, mic", [("S", "<=4"), ("NS", ">=4")])
def test_c2_quiet_inside_possible_set(letter, mic):
    assert no_edition.check([rec(letter, mic)], TABLE) == []


def test_c2_needs_every_edition_to_rule_out():
    # MIC "<=2" is S in synthetic-1 but S or I in synthetic-2, so I is still
    # allowed by synthetic-2 and R by neither.
    assert no_edition.check([rec("I", "<=2")], TABLE) == []
    (f,) = no_edition.check([rec("R", "<=2")], TABLE)
    assert f.implied_letter == "S/I"


def test_c3_and_c4_ignore_undecided_mics():
    # ">=4" is I or R in both editions: C1 and C2 can use it, C3 and C4 cannot.
    records = [rec("S", ">=4", bioproject="PRJSYN5") for _ in range(25)]
    assert old_edition.check(records, TABLE) == []
    (g,) = swap.summarise(records, TABLE)
    assert (g.n, g.n_decidable, g.result) == (25, 0, "too few")


# C3 OLD_EDITION

def test_c3_fires_on_older_edition_letter():
    (f,) = old_edition.check([rec("S", "2")], TABLE)
    assert f.check == "C3_OLD_EDITION"
    assert f.level == "info"
    assert (f.implied_letter, f.version) == ("I", "synthetic-2")
    assert "matches EUCAST synthetic-1 but synthetic-2 gives I" in f.reason


@pytest.mark.parametrize(
    "letter, mic", [("S", "0.5"), ("I", "2"), ("S", "16"), ("S", "<=2")]
)
def test_c3_quiet(letter, mic):
    assert old_edition.check([rec(letter, mic)], TABLE) == []


def test_c3_needs_two_editions():
    table = Table([_bp("synthetic-1", 2, 8)])
    assert old_edition.check([rec("S", "4")], table) == []


# C4 SWAP

def _project(letters_mics, swapped, bioproject="PRJSYN4"):
    out = []
    for letter, mic in letters_mics:
        if swapped:
            letter = swap.swap_letter(letter)
        out.append(rec(letter, mic, bioproject=bioproject))
    return out


CLEAN_20 = [("S", "0.5")] * 10 + [("R", "16")] * 10


def test_c4_fires_on_swapped_bioproject():
    records = _project(CLEAN_20, swapped=True)
    flags = swap.check(records, TABLE)
    assert len(flags) == 20
    assert {f.check for f in flags} == {"C4_SWAP"}
    (g,) = swap.summarise(records, TABLE)
    assert (g.n, g.n_decidable, g.agreement, g.swapped_agreement, g.result) == (
        20, 20, 0.0, 1.0, "flagged",
    )
    assert g.cells == {("R", "S"): 10, ("S", "R"): 10}


def test_c4_quiet_on_clean_bioproject():
    records = _project(CLEAN_20, swapped=False)
    assert swap.check(records, TABLE) == []
    (g,) = swap.summarise(records, TABLE)
    assert g.result == "not flagged" and g.agreement == 1.0


def test_c4_needs_twenty_decidable():
    records = _project(CLEAN_20[:19], swapped=True)
    records.append(rec("S", "<=16", bioproject="PRJSYN4"))  # not decidable
    (g,) = swap.summarise(records, TABLE)
    assert (g.n, g.n_decidable, g.result) == (20, 19, "too few")
    assert swap.check(records, TABLE) == []


def test_c4_leaves_i_unchanged_when_swapping():
    records = _project([("S", "0.5")] * 18 + [("I", "2")] * 2, swapped=True)
    (g,) = swap.summarise(records, TABLE)
    assert g.agreement == pytest.approx(0.10)
    assert g.swapped_agreement == 1.0
    assert g.result == "flagged"
    assert len(swap.check(records, TABLE)) == 18  # the I records are not listed


def test_c4_uses_named_edition_when_present():
    # MIC 2 is S under synthetic-1 and I under synthetic-2 (newest).
    r = rec("S", "2", "EUCAST", "synthetic-1")
    assert swap.implied_for(r, TABLE)[1] == "S"
    assert swap.implied_for(rec("S", "2"), TABLE)[1] == "I"


def test_c4_thresholds():
    assert (swap.SWAP_MIN_N, swap.SWAP_MAX_AGREEMENT, swap.SWAP_MIN_SWAPPED_AGREEMENT) == (
        20, 0.20, 0.90,
    )


# C5 DUPLICATE

def test_c5_fires_on_conflicting_duplicates():
    a = rec("S", "0.5", biosample="SAMDUP1")
    b = rec("R", "0.5", biosample="SAMDUP1")
    flags = duplicate.check([a, b], TABLE)
    assert [f.record_id for f in flags] == [a.record_id, b.record_id]
    assert all(f.check == "C5_DUPLICATE" for f in flags)


def test_c5_fires_on_different_mic():
    a = rec("S", "0.5", biosample="SAMDUP2")
    b = rec("S", "1", biosample="SAMDUP2", drug="NotRealMycin")
    assert len(duplicate.check([a, b], TABLE)) == 2


def test_c5_same_dilution_step_is_not_a_duplicate():
    a = rec("S", "0.06", biosample="SAMDUP5")
    b = rec("S", "0.0625", biosample="SAMDUP5")
    assert duplicate.check([a, b], TABLE) == []
    c = rec("S", "0.125", biosample="SAMDUP5")
    assert len(duplicate.check([a, b, c], TABLE)) == 3


def test_c5_quiet():
    same = [rec("S", "0.5", biosample="SAMDUP3"), rec("susceptible", "0.5", biosample="SAMDUP3")]
    other_drug = [rec("S", "0.5", biosample="SAMDUP4"), rec("R", "16", biosample="SAMDUP4", drug="fakeacillin")]
    blank = [rec("S", "0.5", biosample=""), rec("R", "16", biosample="")]
    assert duplicate.check(same + other_drug + blank, TABLE) == []


def test_c5_needs_no_breakpoint_rows():
    # The table has no CLSI rows, but duplicates need no breakpoints.
    a = rec("S", "0.5", "CLSI", "synthetic-1", biosample="SAMDUP6")
    b = rec("R", "16", "CLSI", "synthetic-1", biosample="SAMDUP6")
    flags = duplicate.check([a, b], TABLE)
    assert [f.record_id for f in flags] == [a.record_id, b.record_id]
    assert all(f.standard == "CLSI" for f in flags)
    result = run_all([a, b], TABLE)
    assert {f.check for f in result.flags} == {"C5_DUPLICATE"}
    assert result.status_counts["no CLSI rows in breakpoint table"] == 2


@pytest.mark.parametrize(
    "kwargs",
    [
        {"drug": ""},
        {"biosample": ""},
        {"mic": ""},
        {"letter": "not defined"},
        {"standard": "NARMS"},
    ],
)
def test_c5_still_needs_biosample_drug_and_usable_record(kwargs):
    a = rec("S", "0.5", biosample="SAMDUP7")
    b = rec(**{"letter": "R", "mic": "16", "biosample": "SAMDUP7", **kwargs})
    c = rec(**{"letter": "S", "mic": "1", "biosample": "SAMDUP7", **kwargs})
    assert duplicate.check([b, c], TABLE) == []
    assert duplicate.check([a], TABLE) == []


# C6 FORMAT

@pytest.mark.parametrize(
    "kwargs, reason",
    [
        ({"mic": "abc"}, "MIC 'abc' cannot be parsed"),
        ({"drug": ""}, "drug is missing"),
        ({"letter": ""}, "letter is missing"),
        ({"letter": "SR"}, "letter 'SR' is not S, I, R or NS"),
    ],
)
def test_c6_fires(kwargs, reason):
    (f,) = record_format.check([rec(**kwargs)], TABLE)
    assert f.check == "C6_FORMAT" and f.reason == reason


def test_c6_quiet_on_clean_records():
    clean = [rec("S", "0.5"), rec("R", ">16/4"), rec("NS", "8"), rec("SDD", "2"),
             rec("susceptible increased exposure", "4")]
    assert record_format.check(clean, TABLE) == []


# Not checkable records are never flagged

@pytest.mark.parametrize(
    "kwargs, status",
    [
        ({"standard": "CLSI", "version": "synthetic-1"}, "no CLSI rows in breakpoint table"),
        ({"standard": "CLSI"}, "no CLSI rows in breakpoint table"),
        ({"standard": "NARMS"}, "unrecognised standard"),
        ({"mic": ""}, "no MIC"),
        ({"letter": "not defined"}, "letter not defined"),
    ],
)
def test_not_checkable_never_flagged(kwargs, status):
    # Each of these would trip C1, C2 and C6 if it were checked. The drug is
    # blank, so C5 leaves them alone too.
    base = {"letter": "SR", "mic": "abc", "biosample": "SAMSKIP", "drug": ""}
    base.update(kwargs)
    other = {"letter": base["letter"] if base["letter"] == "not defined" else "R",
             "mic": "16" if base["mic"] else ""}
    bad = [rec(**base), rec(**{**base, **other})]
    result = run_all(bad, TABLE)
    assert result.flags == []
    assert result.status_counts[status] == 2


def test_blank_standard_default_reads_eucast():
    r = rec("S", "16")
    assert run_all([r], TABLE).status_counts == {"checkable": 1}
    (f,) = no_edition.check([r], TABLE)
    assert f.standard == "EUCAST" and f.standard_recorded == ""


def test_blank_standard_skip():
    table = Table(TABLE.rows, blank_standard="skip")
    blank = [rec("S", "16"), rec("S", "abc"), rec("S", "2")]
    named = rec("S", "16", "EUCAST", "synthetic-2")
    result = run_all(blank + [named], table)
    assert result.status_counts == {"no standard recorded": 3, "checkable": 1}
    assert {f.record_id for f in result.flags} == {named.record_id}
    assert all(f.standard_recorded == "EUCAST" for f in result.flags)


def test_blank_standard_skip_still_runs_c5():
    table = Table(TABLE.rows, blank_standard="skip")
    a = rec("S", "0.5", biosample="SAMDUP8")
    b = rec("R", "16", biosample="SAMDUP8")
    flags = run_all([a, b], table).flags
    assert [f.check for f in flags] == ["C5_DUPLICATE", "C5_DUPLICATE"]
    assert all(f.standard == "" and f.standard_recorded == "" for f in flags)


def test_blank_standard_rejects_unknown_choice():
    with pytest.raises(ValueError):
        Table(TABLE.rows, blank_standard="clsi")


def test_run_all_counts_and_order():
    records = [
        rec("S", "16", "EUCAST", "synthetic-2"),  # C1 + C2
        rec("S", "2"),  # C3
        rec("S", "abc"),  # C6
        rec("S", "0.5", organism="Synthetic group B (not real)"),
        rec("R", "16", "CLSI", "synthetic-1"),
    ]
    result = run_all(records, TABLE)
    assert [f.check for f in result.flags] == [
        "C1_LETTER_MIC", "C2_NO_EDITION", "C3_OLD_EDITION", "C6_FORMAT",
    ]
    assert result.n_records == 5
    assert len(result.flags) == 4
    assert result.n_records_flagged == 3  # the first record has C1 and C2
    assert result.status_counts == {
        "checkable": 2,
        "format problem": 1,
        "no breakpoint for this organism and drug": 1,
        "no CLSI rows in breakpoint table": 1,
    }
