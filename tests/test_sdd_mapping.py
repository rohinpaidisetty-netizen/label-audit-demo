"""SDD mapping tests. All breakpoint values and records here are synthetic, not real."""

from dataclasses import replace

import pytest

from label_audit.breakpoints import BreakpointRow
from label_audit.checks import letter_mic, no_edition, old_edition, run_all, swap
from label_audit.checks.common import (
    SDD_MAPPING_CHOICES,
    Table,
    letter_possible,
    letters_match,
)
from label_audit.mic import parse_mic
from label_audit.records import Record, is_sdd_letter, normalise_letter

GROUP = "Synthetic group A (not real)"
DRUG = "notrealmycin"


def _bp(version, s_le=2, r_ge=8, middle="I", standard="CLSI"):
    return BreakpointRow(
        standard=standard,
        version=version,
        organism_group=GROUP,
        drug=DRUG,
        s_le=s_le,
        r_gt=r_ge if standard == "EUCAST" else None,
        r_ge=None if standard == "EUCAST" else r_ge,
        source="synthetic test values - not real",
        middle_category=middle,
    )


ROW_I = _bp("synthetic-1", middle="I")
ROW_SDD = _bp("synthetic-1", middle="SDD")

_counter = iter(range(1, 10**6))


def rec(letter, mic="4", standard="CLSI", version="synthetic-1", bioproject="PRJSYN1"):
    n = next(_counter)
    return Record(
        record_id=f"r{n}",
        biosample=f"SAMSYN{n}",
        bioproject=bioproject,
        organism=GROUP,
        drug=DRUG,
        letter_raw=letter,
        letter=normalise_letter(letter),
        mic_raw=mic,
        mic=parse_mic(mic),
        mic_error=None,
        standard=standard,
        standard_version=version,
        sdd=is_sdd_letter(letter),
    )


def table(rows, mode):
    return Table(rows, sdd_mapping=mode)


def test_choices_and_default():
    assert SDD_MAPPING_CHOICES == ("as-i", "strict")
    assert Table([ROW_I]).sdd_mapping == "as-i"


def test_rejects_unknown_mode():
    with pytest.raises(ValueError, match="sdd_mapping"):
        Table([ROW_I], sdd_mapping="sdd-as-r")


def test_ns_matching_unchanged():
    for implied in ("I", "R"):
        assert letters_match("NS", implied)
    assert not letters_match("NS", "S")
    assert letter_possible("NS", {"S", "I"})
    assert not letter_possible("NS", {"S"})


# MIC 4 falls in the middle category of every synthetic row here.
# (submitted letter, row middle category, mode) -> C1 flags?
MATRIX = [
    ("I", "I", "as-i", False),
    ("I", "SDD", "as-i", False),
    ("SDD", "I", "as-i", False),
    ("SDD", "SDD", "as-i", False),
    ("NS", "I", "as-i", False),
    ("NS", "SDD", "as-i", False),
    ("I", "I", "strict", False),
    ("I", "SDD", "strict", True),
    ("SDD", "I", "strict", True),
    ("SDD", "SDD", "strict", False),
    ("NS", "I", "strict", False),
    ("NS", "SDD", "strict", False),
]


@pytest.mark.parametrize("letter, middle, mode, flagged", MATRIX)
def test_c1_matrix(letter, middle, mode, flagged):
    flags = letter_mic.check([rec(letter)], table([_bp("synthetic-1", middle=middle)], mode))
    assert bool(flags) is flagged


@pytest.mark.parametrize("letter, middle, mode, flagged", MATRIX)
def test_c2_matrix(letter, middle, mode, flagged):
    flags = no_edition.check([rec(letter)], table([_bp("synthetic-1", middle=middle)], mode))
    assert bool(flags) is flagged


def test_c1_strict_implied_letter_names_sdd():
    (f,) = letter_mic.check([rec("I")], table([ROW_SDD], "strict"))
    assert f.implied_letter == "SDD"
    assert "as SDD, submitted 'I'" in f.reason


def test_c1_strict_sdd_on_i_row():
    (f,) = letter_mic.check([rec("SDD")], table([ROW_I], "strict"))
    assert f.implied_letter == "I"
    assert f.submitted_letter == "SDD"


def test_c1_as_i_implied_letter_never_sdd():
    (f,) = letter_mic.check([rec("SDD", mic="0.5")], table([ROW_SDD], "as-i"))
    assert f.implied_letter == "S"
    (f,) = letter_mic.check([rec("S")], table([ROW_SDD], "as-i"))
    assert f.implied_letter == "I"


def test_strict_does_not_change_s_and_r():
    t = table([ROW_SDD], "strict")
    records = [rec("S", "1"), rec("R", "16"), rec("SDD", "0.5"), rec("SDD", "16")]
    flags = letter_mic.check(records, t)
    assert [f.record_id for f in flags] == [r.record_id for r in records[2:]]
    assert [f.implied_letter for f in flags] == ["S", "R"]


def test_strict_censored_mic_possible_set():
    # ">=4" could be the middle category or R.
    t = table([ROW_SDD], "strict")
    assert letter_mic.check([rec("SDD", ">=4")], t) == []
    (f,) = letter_mic.check([rec("I", ">=4")], t)
    assert f.implied_letter == "SDD/R"
    assert letter_mic.check([rec("NS", ">=4")], t) == []


EDITIONS = [_bp("synthetic-1", middle="I"), _bp("synthetic-2", middle="SDD")]


def test_c2_strict_any_edition_that_fits():
    t = table(EDITIONS, "strict")
    records = [rec(x, standard="CLSI", version="") for x in ("I", "SDD", "NS")]
    assert no_edition.check(records, t) == []


def test_c2_strict_flags_when_no_edition_fits():
    rows = [_bp("synthetic-1", middle="SDD"), _bp("synthetic-2", middle="SDD")]
    (f,) = no_edition.check([rec("I", version="")], table(rows, "strict"))
    assert f.implied_letter == "SDD"
    assert "synthetic-1 gives SDD, synthetic-2 gives SDD" in f.reason
    assert no_edition.check([rec("I", version="")], table(rows, "as-i")) == []


def test_c3_strict():
    r = rec("I", version="")
    (f,) = old_edition.check([r], table(EDITIONS, "strict"))
    assert f.implied_letter == "SDD"
    assert "matches CLSI synthetic-1 but synthetic-2 gives SDD" in f.reason
    assert old_edition.check([r], table(EDITIONS, "as-i")) == []
    assert old_edition.check([rec("SDD", version="")], table(EDITIONS, "strict")) == []


def _sdd_project(mode, middle):
    records = [rec("SDD", "4", bioproject="PRJSYN9") for _ in range(10)]
    records += [rec("S", "1", bioproject="PRJSYN9") for _ in range(10)]
    (g,) = swap.summarise(records, table([_bp("synthetic-1", middle=middle)], mode))
    return g


def test_c4_agreement_by_mode():
    assert _sdd_project("as-i", "I").agreement == 1.0
    assert _sdd_project("strict", "SDD").agreement == 1.0
    g = _sdd_project("strict", "I")
    assert (g.agreement, g.swapped_agreement, g.result) == (0.5, 0.0, "not flagged")


def test_c4_cells_keep_i():
    for mode, middle in (("as-i", "I"), ("strict", "SDD"), ("strict", "I")):
        assert _sdd_project(mode, middle).cells == {("I", "I"): 10, ("S", "S"): 10}


def test_c4_implied_for_strict():
    t = table([ROW_SDD], "strict")
    assert swap.implied_for(rec("I"), t)[1] == "SDD"
    assert swap.implied_for(rec("I"), table([ROW_SDD], "as-i"))[1] == "I"


def _mixed():
    letters_mics = [("S", "1"), ("I", "4"), ("SDD", "4"), ("NS", "4"), ("R", "16"),
                    ("SDD", "0.5"), ("I", "16"), ("NS", "1"), ("SDD", ">=4")]
    out = []
    for version in ("synthetic-1", "synthetic-2", ""):
        out += [rec(x, m, version=version) for x, m in letters_mics]
    return out


def test_as_i_ignores_middle_category():
    records = _mixed()
    plain = [_bp("synthetic-1"), _bp("synthetic-2", 1, 4)]
    marked = [replace(r, middle_category="SDD") for r in plain]
    base = run_all(records, Table(plain))
    for rows in (plain, marked):
        result = run_all(records, Table(rows, sdd_mapping="as-i"))
        assert result.flags == base.flags
        assert result.status_counts == base.status_counts
        assert [(g.agreement, g.cells, g.result) for g in result.summaries] == [
            (g.agreement, g.cells, g.result) for g in base.summaries
        ]


def test_strict_on_i_only_table_differs_only_for_sdd_letters():
    records = _mixed()
    rows = [_bp("synthetic-1"), _bp("synthetic-2", 1, 4)]
    as_i = run_all(records, Table(rows)).flags
    strict = run_all(records, Table(rows, sdd_mapping="strict")).flags
    sdd_ids = {r.record_id for r in records if r.sdd}
    assert [f for f in as_i if f.record_id not in sdd_ids] == [
        f for f in strict if f.record_id not in sdd_ids
    ]
    assert len(strict) > len(as_i)


def test_eucast_rows_in_strict_mode():
    # EUCAST rows have no SDD, so a submitted SDD never fits their middle category.
    row = _bp("synthetic-1", standard="EUCAST")
    t = table([row], "strict")
    (f,) = letter_mic.check([rec("SDD", standard="EUCAST")], t)
    assert f.implied_letter == "I"
    assert letter_mic.check([rec("I", standard="EUCAST")], t) == []
