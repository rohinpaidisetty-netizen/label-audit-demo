"""Seeded simulation of S/R swaps. Breakpoints and records are synthetic, not real."""

import random

from label_audit.breakpoints import BreakpointRow, interpret
from label_audit.checks import swap
from label_audit.checks.common import Table
from label_audit.mic import parse_mic
from label_audit.records import Record

ROW = BreakpointRow(
    standard="EUCAST",
    version="synthetic-1",
    organism_group="Synthetic group A (not real)",
    drug="notrealmycin",
    s_le=2,
    r_gt=8,
    r_ge=None,
    source="synthetic test values - not real",
)

# About 5% of MICs fall in the I zone (4 and 8), which a swap leaves alone.
MICS = ["0.25", "0.5", "1", "2", "4", "8", "16", "32", "64"]
WEIGHTS = [12, 12, 12, 12, 2.5, 2.5, 15, 16, 16]


def _build(rng):
    records, swapped = [], set()
    swapped_ids = set(rng.sample(range(30), 10))
    for p in range(30):
        bioproject = f"PRJSYN{p:03d}"
        if p in swapped_ids:
            swapped.add(bioproject)
        for i in range(rng.randint(20, 60)):
            mic = parse_mic(rng.choices(MICS, WEIGHTS)[0])
            letter = interpret(mic, ROW).category
            if bioproject in swapped:
                letter = swap.swap_letter(letter)
            records.append(
                Record(
                    record_id=f"{bioproject}-{i}",
                    biosample=f"SAMSYN{p:03d}{i:03d}",
                    bioproject=bioproject,
                    organism=ROW.organism_group,
                    drug=ROW.drug,
                    letter_raw=letter,
                    letter=letter,
                    mic_raw=mic.raw,
                    mic=mic,
                    mic_error=None,
                    standard="EUCAST",
                    standard_version="synthetic-1",
                )
            )
    return records, swapped


def test_seeded_swap_simulation():
    records, swapped = _build(random.Random(20261127))
    summaries = swap.summarise(records, Table([ROW]))
    assert len(summaries) == 30
    flagged = {g.bioproject for g in summaries if g.result == "flagged"}
    clean = {g.bioproject for g in summaries} - swapped
    assert len(swapped) == 10 and len(clean) == 20
    assert len(flagged & swapped) >= 9
    assert flagged & clean == set()
