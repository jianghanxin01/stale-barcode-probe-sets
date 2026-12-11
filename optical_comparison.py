"""Both update directions, class-aware binary confidence, and held-out publisher.

Run from any directory after experiment.py. Uses Python's standard library only.
See results/optical_{directional,matched,transfer,holdout_masks,pair_outcomes}.csv.
"""
import csv
import math
import random
from dataclasses import dataclass
from itertools import combinations

from audit import changes, ean13, margin, optimum
from experiment import ROOT
from optical import Case, SETTINGS, evaluate, optical_cases, scanlines
from optical_sensitivity import GRID, SEEDS, write


TEST_SEEDS = (57132, 57133, 57134, 57135, 57136)
TERNARY_WIDTH = 0.15
SCORE_NAMES = ("weakest", "residual")
DIRECTIONS = ("forward", "reverse")


@dataclass
class Counts:
    n: int = 0
    accepted: int = 0
    false_accept: int = 0
    false_reject: int = 0

    def record(self, stale_truth, state):
        fresh, stale = state
        assert not (fresh and stale)  # Decisive mask.
        self.n += 1
        self.accepted += fresh or stale
        self.false_accept += stale_truth and fresh
        self.false_reject += not stale_truth and stale

    def rejected(self):
        self.n += 1

    def fields(self):
        return dict(n=self.n, accepted=self.accepted, reread=self.n-self.accepted,
                    false_accept=self.false_accept, false_reject=self.false_reject)


def truth_errors(stale_truth, state):
    return int(stale_truth and state[0]), int(not stale_truth and state[1])


def select_direction(cases, direction):
    if direction == "forward":
        return cases
    return [c._replace(old=c.target, target=c.old) for c in cases]


def margin_difference(line):
    """Best stale squared loss minus fresh loss, via a length-constrained prefix scan."""
    case = line.case
    samples = {x: (2*int(case.target[x-1])-1)*(2*line.intensities[x]-1)
               for x in case.sparse}
    sums = [0.0]
    for x in case.changed:
        sums.append(sums[-1] + samples.get(x, 0.0))
    best = math.inf
    max_left = 0.0
    for end in range(case.k, len(sums)):
        max_left = max(max_left, sums[end-case.k])
        best = min(best, sums[end]-max_left)
    return best


def explicit_difference(line):
    """Small cross-check using literal templates and squared residuals."""
    c = line.case
    fresh = sum((line.intensities[x]-int(c.target[x-1]))**2 for x in c.sparse)
    value = math.inf
    for start in range(len(c.changed)-c.k+1):
        for end in range(start+c.k-1, len(c.changed)):
            left, right = c.changed[start], c.changed[end]
            loss = sum((line.intensities[x]-int((c.old if left <= x <= right
                                                 else c.target)[x-1]))**2 for x in c.sparse)
            value = min(value, loss)
    return value-fresh


def binary_scores(line, state):
    predicted_fresh = state[0]
    weakest = min(abs(line.intensities[x]-0.5) for x in line.case.sparse)
    diff = margin_difference(line)
    return weakest, diff if predicted_fresh else -diff


def prefix_error_counts(candidates, idx):
    # Stable sorting preserves the generator's order in the event of exact ties.
    ordered = sorted(candidates, key=lambda row: -row[idx])
    totals = [(0, 0)]
    for row in ordered:
        fa, fr = totals[-1]
        totals.append((fa+row[2], fr+row[3]))
    return totals


def calibration_threshold(candidates, idx, quota):
    values = sorted((row[idx] for row in candidates), reverse=True)
    assert 0 < quota < len(values) and values[quota-1] > values[quota]
    return (values[quota-1]+values[quota])/2


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def princeton_cases():
    ids = [r["isbn"] for r in read_rows(ROOT/"data"/"princeton_paperbacks.csv")]
    original_ids = {r["isbn"] for r in read_rows(ROOT/"data"/"catalog.csv")}
    assert len(set(ids)) == len(ids) == 47 and set(ids).isdisjoint(original_ids)
    encoded = {x: ean13(x) for x in ids}
    cases, rows = [], []
    for left, right in combinations(ids, 2):
        old, target = encoded[left], encoded[right]
        d = changes(old, target)
        k = min(8, len(d))
        mask = optimum(d, k, 3, 4)
        rows.append(dict(left_isbn=left, right_isbn=right, changes=len(d), k=k,
                         feasible=int(mask is not None),
                         probes="" if mask is None else " ".join(map(str, mask))))
        if mask is not None:
            assert margin(d, mask, k, 3) >= 4
            cases.append(Case(old,target,d,mask,k,3,1,1))
    write("optical_holdout_masks.csv", rows)
    return cases, len(rows)


def directed_experiments():
    cases = optical_cases()
    pair_names = [(r["old"], r["new"]) for r in read_rows(ROOT/"results"/"masks.csv")
                  if r["rule"] == "clipped" and r["cap"] == "8" and r["group"] == "catalog"
                  and r["status"] == "feasible"]
    assert len(cases) == len(pair_names) == 319
    directional, matched, per_pair, calibration = [], [], [], []
    calibration_quota = 0
    for seed in SEEDS:
        for direction in DIRECTIONS:
            current = select_direction(cases, direction)
            # Reseeding each direction pairs the continuous draws on every book pair.
            rng = random.Random(seed)
            for aperture, shift in SETTINGS:
                readers = ("ternary_optimal","binary_optimal","ternary_all")
                counts = {reader: Counts() for reader in readers}
                is_strong = (aperture, shift) == SETTINGS[-1]
                if is_strong:
                    curves = {delta: Counts() for delta in GRID}
                    pair_counts = [Counts() for _ in current]
                    candidates = []
                for idx, line in enumerate(scanlines(current, aperture, shift, rng)):
                    hard, _, _ = evaluate(line, line.case.sparse, 0)
                    ternary, _, _ = evaluate(line, line.case.sparse, TERNARY_WIDTH)
                    full, _, _ = evaluate(line, line.case.changed, TERNARY_WIDTH)
                    for reader, state in zip(readers, (ternary, hard, full)):
                        counts[reader].record(line.stale, state)
                    if not is_strong:
                        continue
                    pair_counts[idx//8].record(line.stale, ternary)
                    if seed == SEEDS[0] and idx % 127 == 0:
                        assert math.isclose(margin_difference(line), explicit_difference(line),
                                            abs_tol=1e-10)
                    if any(hard):
                        candidates.append((*binary_scores(line, hard),*truth_errors(line.stale, hard)))
                    for delta in GRID:
                        if delta == 0:
                            state = hard
                        elif delta == TERNARY_WIDTH:
                            state = ternary
                        else:
                            state, _, _ = evaluate(line, line.case.sparse, delta)
                        curves[delta].record(line.stale, state)
                for reader in readers:
                    directional.append(dict(seed=seed, direction=direction, aperture=aperture,
                                            shift_bound=shift, reader=reader, **counts[reader].fields()))
                if not is_strong:
                    continue
                weak, residual = [prefix_error_counts(candidates, j) for j in (0,1)]
                for delta, summary in curves.items():
                    quota = summary.accepted
                    wfa,wfr = weak[quota] if quota <= len(candidates) else ("","")
                    rfa,rfr = residual[quota] if quota <= len(candidates) else ("","")
                    matched.append(dict(seed=seed, direction=direction, half_width=delta,
                                        n=summary.n, accepted=quota, ternary_fa=summary.false_accept,
                                        ternary_fr=summary.false_reject, weakest_fa=wfa,
                                        weakest_fr=wfr, residual_fa=rfa, residual_fr=rfr))
                for (left,right), summary in zip(pair_names, pair_counts):
                    per_pair.append(dict(seed=seed, direction=direction, left_isbn=left,
                                         right_isbn=right, **summary.fields()))
                if seed == SEEDS[0]:
                    calibration.extend(candidates)
                    calibration_quota += curves[TERNARY_WIDTH].accepted
    write("optical_directional.csv", directional)
    write("optical_matched.csv", matched)
    write("optical_pair_outcomes.csv", per_pair)
    return [calibration_threshold(calibration, j, calibration_quota) for j in (0,1)]


def transfer_experiments(thresholds):
    test_cases, total_pairs = princeton_cases()
    rows = []
    for seed in TEST_SEEDS:
        for direction in DIRECTIONS:
            cases = select_direction(test_cases, direction)
            counts = {name: Counts() for name in ("ternary", *SCORE_NAMES)}
            # This independent panel starts directly at the strongest optical setting.
            for line in scanlines(cases, *SETTINGS[-1], random.Random(seed)):
                ternary, _, _ = evaluate(line, line.case.sparse, TERNARY_WIDTH)
                counts["ternary"].record(line.stale, ternary)
                hard, _, _ = evaluate(line, line.case.sparse, 0)
                if not any(hard):
                    for name in SCORE_NAMES:
                        counts[name].rejected()
                    continue
                for name, score, cutoff in zip(SCORE_NAMES, binary_scores(line, hard), thresholds):
                    if score >= cutoff:
                        counts[name].record(line.stale, hard)
                    else:
                        counts[name].rejected()
            for name, cutoff in zip(("ternary",*SCORE_NAMES), (TERNARY_WIDTH,*thresholds)):
                rows.append(dict(panel="Princeton", seed=seed, direction=direction, reader=name,
                                 threshold=cutoff, total_pairs=total_pairs,
                                 feasible_pairs=len(cases), **counts[name].fields()))
    write("optical_transfer.csv",rows)


if __name__ == "__main__":
    (ROOT/"results").mkdir(exist_ok=True)
    cutoffs = directed_experiments()
    print("Pooled OpenStax cutoffs (weakest probe, residual difference):", *cutoffs, flush=True)
    transfer_experiments(cutoffs)
