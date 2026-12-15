"""Learned check: letters that a model trained on the other labs finds unlikely.

This applies confident learning (Northcutt, Jiang & Chuang, Journal of
Artificial Intelligence Research 70, 2021) with a small, interpretable model.
For each testing standard, organism and drug, two logistic regressions on
log2 MIC give P(not S) and P(R). Predictions are out of fold: labs are split
into folds and each lab is scored by a model trained only on the other labs,
so a lab's own letters never train the model that judges them.

No breakpoint table is used. The model learns where the S/I/R cutoffs fall
from the data, so it also works for results tested under CLSI, whose tables
label-audit can't ship. Labs are weighted equally, so one large lab can't
outvote the rest. A learned flag means "most other labs give a different
letter for this MIC", not that the letter is wrong.
"""

import math
import random
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from functools import lru_cache

from label_audit.mic import MIC, bounds, snap

CODE = "AI_UNUSUAL"
MIN_RESULTS = 30
MIN_LABS = 3
MIN_CLASS = 5
FOLDS = 5
RIDGE = 0.5
MAX_ITER = 50
LETTERS = ("S", "I", "R")


def log2_mic(rec) -> float | None:
    """One number per MIC on the doubling-dilution scale.

    "<=0.25" is read as 0.25 and ">16" as 32: the nearest step the reading
    allows.
    """
    if rec.mic is None:
        return None
    return _log2_step(rec.mic.sign, rec.mic.value)


@lru_cache(maxsize=None)
def _log2_step(sign: str, value: float) -> float:
    low, high = bounds(MIC(value=snap(value), sign=sign, raw=""))
    chosen = high if math.isfinite(high) and sign in ("<", "<=") else low
    if not (chosen and math.isfinite(chosen) and chosen > 0):
        chosen = snap(value)
    return float(round(math.log2(chosen)))


def _sigmoid(z: float) -> float:
    if z >= 0:
        return 1.0 / (1.0 + math.exp(-z))
    e = math.exp(z)
    return e / (1.0 + e)


def fit_logistic(points: dict) -> tuple[float, float] | None:
    """Weighted logistic regression of y on x, ridge on the slope only.

    points maps (x, y) to a count, y in {0, 1}. Returns (intercept, slope),
    or None when one outcome is missing.
    """
    n1 = sum(w for (x, y), w in points.items() if y == 1)
    n0 = sum(w for (x, y), w in points.items() if y == 0)
    if n1 == 0 or n0 == 0:
        return None
    b0, b1 = math.log(n1 / n0), 0.0
    for _ in range(MAX_ITER):
        g0 = g1 = h00 = h01 = h11 = 0.0
        for (x, y), w in points.items():
            p = _sigmoid(b0 + b1 * x)
            r = w * (y - p)
            s = w * p * (1 - p)
            g0 += r
            g1 += r * x
            h00 += s
            h01 += s * x
            h11 += s * x * x
        g1 -= RIDGE * b1
        h11 += RIDGE
        det = h00 * h11 - h01 * h01
        if det <= 1e-12:
            break
        d0 = (h11 * g0 - h01 * g1) / det
        d1 = (h00 * g1 - h01 * g0) / det
        b0, b1 = b0 + d0, b1 + d1
        if abs(d0) + abs(d1) < 1e-8:
            break
    return b0, b1


@dataclass
class Model:
    not_s: tuple[float, float] | None
    r: tuple[float, float] | None
    n: int
    labs: int

    def rising(self) -> bool:
        """Resistance must rise with the MIC, or the letters make no sense."""
        return all(m is None or m[1] > 0 for m in (self.not_s, self.r)) and (
            self.not_s is not None or self.r is not None)

    def probs(self, x: float) -> dict[str, float]:
        a = _sigmoid(self.not_s[0] + self.not_s[1] * x) if self.not_s else (
            _sigmoid(self.r[0] + self.r[1] * x) if self.r else 0.0)
        b = _sigmoid(self.r[0] + self.r[1] * x) if self.r else 0.0
        b = min(a, b)
        return {"S": 1.0 - a, "I": a - b, "R": b}


def _balanced(per_lab: dict, labs) -> Counter:
    """Pool labs so that each lab carries the same total weight.

    Without this one large lab, for example one that reversed S and R, would
    outvote every other lab and drag the learned cutoff with it.
    """
    labs = list(labs)
    n_total = sum(sum(per_lab[lab].values()) for lab in labs)
    pooled = Counter()
    for lab in labs:
        n_lab = sum(per_lab[lab].values())
        if n_lab:
            w = n_total / (len(labs) * n_lab)
            for key, n in per_lab[lab].items():
                pooled[key] += n * w
    return pooled


def _fit(counts: Counter) -> Model:
    """counts maps (x, letter) to a weight."""
    not_s, r = {}, {}
    for (x, letter), n in counts.items():
        not_s[(x, int(letter != "S"))] = not_s.get((x, int(letter != "S")), 0) + n
        r[(x, int(letter == "R"))] = r.get((x, int(letter == "R")), 0) + n
    return Model(fit_logistic(not_s), fit_logistic(r), round(sum(counts.values())), 0)


def stump_range(counts: Counter, positive) -> tuple[float, float] | None:
    """Every cutoff c (in log2 steps) that best separates the letters.

    A result counts as right when letter-is-positive matches x > c. Returns
    the lowest and highest best c, because when no MIC falls between two
    steps the data cannot tell those cutoffs apart.
    """
    xs = sorted({x for x, _ in counts})
    if not xs:
        return None
    # Every dilution step in range, observed or not, is a candidate cutoff.
    cands = list(range(int(xs[0]) - 1, int(xs[-1]) + 1))
    score = {c: sum(n for (x, l), n in counts.items() if positive(l) == (x > c)) for c in cands}
    best = max(score.values())
    good = [c for c in cands if score[c] >= best - 1e-9]
    return min(good), max(good)


def p_given(probs: dict, letter: str) -> float:
    return probs["I"] + probs["R"] if letter == "NS" else probs[letter]


def learned_cutoffs(g) -> dict:
    """The S <= and R > cutoffs that best fit the letters, as mg/L ranges."""
    def mgl(rng):
        return None if rng is None else [2.0 ** rng[0], 2.0 ** rng[1]]
    s = stump_range(g.pooled, lambda l: l != "S")
    r = stump_range(g.pooled, lambda l: l == "R")
    return {"s_le": mgl(s), "r_gt": mgl(r)}


@dataclass
class Group:
    standard: str
    organism: str
    drug: str
    records: list = field(default_factory=list)
    status: str = "learned"
    full: Model | None = None
    fold_of: dict = field(default_factory=dict)
    fold_models: dict = field(default_factory=dict)
    pooled: Counter = field(default_factory=Counter)


def _key(rec) -> tuple[str, str, str]:
    return (rec.standard or "no standard", rec.organism, rec.drug.casefold())


def _thresholds(scored) -> dict:
    """Confident-learning thresholds: mean predicted probability of each
    letter among the results given that letter."""
    sums, ns = Counter(), Counter()
    for letter, p in scored:
        if letter in LETTERS:
            sums[letter] += p[letter]
            ns[letter] += 1
    return {c: (sums[c] / ns[c] if ns[c] >= MIN_CLASS else 0.5) for c in LETTERS}


def _judge(letter: str, p: dict, thresholds: dict) -> dict:
    confident = [c for c in LETTERS if p[c] >= thresholds[c]]
    best = max(confident, key=lambda c: p[c]) if confident else max(p, key=p.get)
    pg = p_given(p, letter)
    given = "IR" if letter == "NS" else letter
    return {"probs": p, "p_given": pg, "ai_letter": best,
            "flag": bool(confident) and best not in given and pg < 0.5}


def load_public(data: dict | None) -> dict:
    """Public models keyed like groups, from the JSON train_public_model writes."""
    out = {}
    for m in (data or {}).get("models", []):
        model = Model(tuple(m["not_s"]) if m["not_s"] else None,
                      tuple(m["r"]) if m["r"] else None, m["n"], m["labs"])
        out[(m["standard"], m["organism"], m["drug"])] = (model, m["thresholds"])
    return out


def audit(records, seed: int = 7, public: dict | None = None) -> dict:
    """Score every usable record; return groups and per-record scores.

    Groups with enough labs in the file are scored by cross-validation within
    the file. Others fall back to the public model for that standard,
    organism and drug, when there is one.
    """
    public = public or {}
    groups: dict[tuple, Group] = {}
    for rec in records:
        if rec.letter not in ("S", "I", "R", "NS") or log2_mic(rec) is None:
            continue
        if rec.standard not in ("EUCAST", "CLSI"):
            continue
        k = _key(rec)
        g = groups.get(k)
        if g is None:
            g = groups[k] = Group(k[0], rec.organism, rec.drug)
        g.records.append(rec)

    rng = random.Random(seed)
    scores: dict[str, dict] = {}
    for g in groups.values():
        labs = sorted({r.bioproject for r in g.records})
        letters = Counter(r.letter for r in g.records if r.letter in LETTERS)
        reason = None
        if len(g.records) < MIN_RESULTS:
            reason = "too few results"
        elif len(labs) < MIN_LABS:
            reason = "too few labs"
        elif letters["S"] < MIN_CLASS or letters["I"] + letters["R"] < MIN_CLASS:
            reason = "almost all one letter"
        if reason:
            pub = public.get((g.standard, g.organism, g.drug.casefold()))
            if pub is None:
                g.status = reason
                continue
            g.status = "public model"
            g.full, thresholds = pub
            for r in g.records:
                scores[r.record_id] = _judge(r.letter, g.full.probs(log2_mic(r)), thresholds)
            continue

        per_lab: dict[str, Counter] = defaultdict(Counter)
        for r in g.records:
            if r.letter in LETTERS:
                per_lab[r.bioproject][(log2_mic(r), r.letter)] += 1
        g.pooled = _balanced(per_lab, per_lab)
        g.full = _fit(g.pooled)
        g.full.labs = len(labs)
        if not g.full.rising():
            g.status = "letters don't rise with MIC"
            continue

        order = labs[:]
        rng.shuffle(order)
        n_folds = min(FOLDS, len(labs))
        fold_labs = defaultdict(list)
        for i, lab in enumerate(order):
            fold_labs[i % n_folds].append(lab)
            g.fold_of[lab] = i % n_folds
        for f, held in fold_labs.items():
            held_set = set(held)
            m = _fit(_balanced(per_lab, [lab for lab in per_lab if lab not in held_set]))
            m.labs = len(labs) - len(held)
            g.fold_models[f] = m if m.rising() else None

        # Out-of-fold probabilities, then confident-learning thresholds:
        # the mean predicted probability of each letter among results given it.
        oof = []
        for r in g.records:
            m = g.fold_models.get(g.fold_of[r.bioproject])
            if m is None:
                continue
            oof.append((r, m.probs(log2_mic(r))))
        thresholds = _thresholds((r.letter, p) for r, p in oof)
        for r, p in oof:
            scores[r.record_id] = _judge(r.letter, p, thresholds)

    return {"groups": groups, "scores": scores}


def group_rows(result: dict, table=None) -> list[dict]:
    """One row per group for the page, with learned and published cutoffs."""
    rows = []
    for g in result["groups"].values():
        row = {"standard": g.standard, "organism": g.organism, "drug": g.drug,
               "n": len(g.records), "labs": len({r.bioproject for r in g.records}),
               "status": g.status, "flags": 0}
        if g.status == "public model":
            row["flags"] = sum(1 for r in g.records
                               if result["scores"].get(r.record_id, {}).get("flag"))
        if g.status == "learned":
            cut = learned_cutoffs(g)
            row.update(learned_s_le=cut["s_le"], learned_r_gt=cut["r_gt"],
                       flags=sum(1 for r in g.records
                                 if result["scores"].get(r.record_id, {}).get("flag")))
            if table is not None and g.standard == "EUCAST":
                eds = table.editions("EUCAST", g.drug, g.organism)
                if eds:
                    row["published"] = {"version": eds[-1].version, "s_le": eds[-1].s_le,
                                        "r_gt": eds[-1].r_gt}
        rows.append(row)
    rank = {"learned": 0, "public model": 1}
    rows.sort(key=lambda d: (rank.get(d["status"], 2), -d["n"]))
    return rows


def scorer(result: dict, rec) -> dict | None:
    """Which model scored this record: source, results and labs it learned from."""
    g = result["groups"].get(_key(rec))
    if g is None or g.status not in ("learned", "public model"):
        return None
    m = g.full if g.status == "public model" else g.fold_models.get(g.fold_of.get(rec.bioproject))
    if m is None:
        return None
    return {"source": "public" if g.status == "public model" else "file",
            "trained_on": m.n, "trained_labs": m.labs}


def curve(result: dict, rec) -> dict | None:
    """The model that scored this record, as S/I/R probabilities by MIC."""
    g = result["groups"].get(_key(rec))
    if g is None or g.status not in ("learned", "public model"):
        return None
    m = g.full if g.status == "public model" else g.fold_models.get(g.fold_of.get(rec.bioproject))
    if m is None:
        return None
    xs = sorted({log2_mic(r) for r in g.records})
    lo, hi = int(min(xs)) - 2, int(max(xs)) + 2
    return {
        "points": [{"k": k, **m.probs(k)} for k in range(lo, hi + 1)],
        "trained_on": m.n,
        "trained_labs": m.labs,
        "source": "public" if g.status == "public model" else "file",
        "k": log2_mic(rec),
    }


def train_public(records, min_labs: int = 5) -> dict:
    """Fit one lab-balanced model per standard, organism and drug on all labs.

    Used by web/train_public_model.py. Thresholds come from the training
    results themselves.
    """
    groups = defaultdict(lambda: defaultdict(Counter))
    for rec in records:
        if rec.letter not in LETTERS or rec.standard not in ("EUCAST", "CLSI"):
            continue
        x = log2_mic(rec)
        if x is None:
            continue
        groups[_key(rec)][rec.bioproject][(x, rec.letter)] += 1
    models = []
    for (standard, organism, drug), per_lab in sorted(groups.items()):
        n = sum(sum(c.values()) for c in per_lab.values())
        letters = Counter()
        for c in per_lab.values():
            for (_, letter), k in c.items():
                letters[letter] += k
        if (len(per_lab) < min_labs or n < MIN_RESULTS or letters["S"] < MIN_CLASS
                or letters["I"] + letters["R"] < MIN_CLASS):
            continue
        model = _fit(_balanced(per_lab, per_lab))
        if not model.rising():
            continue
        scored = []
        for c in per_lab.values():
            for (x, letter), k in c.items():
                scored.extend([(letter, model.probs(x))] * k)
        models.append({
            "standard": standard, "organism": organism, "drug": drug,
            "not_s": list(model.not_s) if model.not_s else None,
            "r": list(model.r) if model.r else None,
            "n": n, "labs": len(per_lab),
            "thresholds": {k: round(v, 6) for k, v in _thresholds(scored).items()},
        })
    return {"models": models}
