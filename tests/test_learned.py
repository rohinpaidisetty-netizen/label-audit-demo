"""The learned check's building blocks."""

import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "web"))

import learned  # noqa: E402


def test_logistic_slope_rises_with_mic():
    points = {(-2.0, 0): 30, (-1.0, 0): 25, (0.0, 0): 10, (0.0, 1): 2,
              (2.0, 1): 20, (4.0, 1): 30}
    b0, b1 = learned.fit_logistic(points)
    assert b1 > 0
    assert learned._sigmoid(b0 + b1 * -2) < 0.2 < 0.8 < learned._sigmoid(b0 + b1 * 4)


def test_one_outcome_only_gives_no_model():
    assert learned.fit_logistic({(0.0, 0): 5, (1.0, 0): 3}) is None


def test_stump_range_spans_steps_no_mic_falls_on():
    # S at 1 mg/L (step 0), R at 16 mg/L (step 4): any cutoff from 1 to 8 fits.
    counts = Counter({(0.0, "S"): 10, (4.0, "R"): 10})
    assert learned.stump_range(counts, lambda l: l != "S") == (0, 3)


def test_each_lab_carries_equal_weight():
    per_lab = {"big": Counter({(0.0, "R"): 90}), "small": Counter({(0.0, "S"): 10})}
    pooled = learned._balanced(per_lab, per_lab)
    assert abs(pooled[(0.0, "R")] - pooled[(0.0, "S")]) < 1e-9
    assert abs(sum(pooled.values()) - 100) < 1e-9


def test_probabilities_sum_to_one():
    m = learned.Model((-2.0, 1.5), (-4.0, 1.5), 100, 5)
    for k in range(-4, 6):
        p = m.probs(k)
        assert abs(sum(p.values()) - 1) < 1e-12 and min(p.values()) >= 0
