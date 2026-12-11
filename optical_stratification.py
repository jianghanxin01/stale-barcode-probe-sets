"""True-state coverage on Princeton and sensitivity to minimum-mask choice on OpenStax."""

import random
from fractions import Fraction

from audit import changes, ean13, optimum
from experiment import ROOT
from optical import Case, SETTINGS, evaluate, optical_cases, scanlines
from optical_comparison import (Counts, DIRECTIONS, SCORE_NAMES, TERNARY_WIDTH, TEST_SEEDS,
                                binary_scores, read_rows, select_direction)
from optical_sensitivity import SEEDS, strongest_lines, write
from verify import direct_rows


def princeton_by_truth():
    """Apply the frozen calibration cutoffs to the paired holdout samples in Table 5."""
    records = read_rows(ROOT / "results" / "optical_transfer.csv")
    rules = ("ternary", *SCORE_NAMES)
    cutoffs = {rule: float(next(r["threshold"] for r in records if r["reader"] == rule))
               for rule in rules}
    for row in records:
        assert float(row["threshold"]) == cutoffs[row["reader"]]
    archived = {(int(r["seed"]), r["direction"], r["reader"]): r for r in records}

    cases = []
    for row in read_rows(ROOT / "results" / "optical_holdout_masks.csv"):
        if row["feasible"] == "1":
            old, target = ean13(row["left_isbn"]), ean13(row["right_isbn"])
            mask = tuple(map(int, row["probes"].split()))
            cases.append(Case(old, target, changes(old, target), mask, int(row["k"]), 3, 1, 1))

    observations = {(truth, rule): Counts() for truth in ("fresh", "stale") for rule in rules}
    for seed in TEST_SEEDS:
        for direction in DIRECTIONS:
            by_rule = {rule: Counts() for rule in rules}
            cases_in_order = select_direction(cases, direction)
            for line in scanlines(cases_in_order, *SETTINGS[-1], random.Random(seed)):
                truth = "stale" if line.stale else "fresh"
                hard, _, _ = evaluate(line, line.case.sparse, 0)
                ternary, _, _ = evaluate(line, line.case.sparse, cutoffs["ternary"])
                verdicts = {"ternary": ternary}
                if any(hard):
                    for name, score in zip(SCORE_NAMES, binary_scores(line, hard)):
                        if score >= cutoffs[name]:
                            verdicts[name] = hard
                for name in rules:
                    state = verdicts.get(name, (False, False))
                    observations[truth, name].record(line.stale, state)
                    by_rule[name].record(line.stale, state)
            for name, summary in by_rule.items():
                reference = archived[seed, direction, name]
                assert all(value == int(reference[key]) for key, value in summary.fields().items())
    rows = [dict(truth=truth, reader=rule, **summary.fields(), coverage=summary.accepted / summary.n)
            for (truth, rule), summary in observations.items()]
    return rows


def reflect(points, length):
    """Reflect one-based coordinates and return them in increasing order."""
    return tuple(length + 1 - x for x in reversed(points))


def openstax_minimum_masks():
    """Compare both designs on the same physical intensities in each update direction."""
    cases = optical_cases()
    reflected_masks = {}
    changed_count = 0
    for case in cases:
        length = len(case.target)
        q = case.s + 2 * case.f + 1
        reverse_design = optimum(reflect(case.changed, length), case.k, case.g, q)
        mask = reflect(reverse_design, length)
        assert len(mask) == len(case.sparse)
        constraints = direct_rows(case.changed, case.k, case.g)
        for candidate in (mask, case.sparse):
            bits = sum(1 << case.changed.index(x) for x in candidate)
            assert all((row & bits).bit_count() >= q for row in constraints)
        reflected_masks[case.changed] = mask
        changed_count += mask != case.sparse

    print(f"OpenStax pairs with different minimum masks: {changed_count}/{len(cases)}")
    original = {(int(row["seed"]), row["direction"]): row
                for row in read_rows(ROOT / "results" / "optical_directional.csv")
                if row["reader"] == "ternary_optimal" and
                (float(row["aperture"]), float(row["shift_bound"])) == SETTINGS[-1]}
    rows = []
    for seed in SEEDS:
        for direction in DIRECTIONS:
            totals = {name: Counts() for name in ("original", "reflected")}
            for line in strongest_lines(select_direction(cases, direction), seed):
                for name, mask in (("original", line.case.sparse),
                                   ("reflected", reflected_masks[line.case.changed])):
                    state, _, _ = evaluate(line, mask, TERNARY_WIDTH)
                    totals[name].record(line.stale, state)
            for name, summary in totals.items():
                fields = summary.fields()
                if name == "original":
                    reference = original[seed, direction]
                    assert all(value == int(reference[key]) for key, value in fields.items())
                rows.append(dict(seed=seed, direction=direction, traversal=name, **fields))
    return rows


if __name__ == "__main__":
    truth_rows = princeton_by_truth()
    write("optical_holdout_by_truth.csv", truth_rows)
    rates = {(row["truth"], row["reader"]): Fraction(row["accepted"], row["n"])
             for row in truth_rows}
    differences = [rates[truth, "residual"] - rates[truth, "ternary"]
                   for truth in ("fresh", "stale")]
    crossover = -differences[0] / (differences[1] - differences[0])
    print(f"Princeton coverage crossover at stale fraction {crossover} ({float(crossover):.2%})")
    write("optical_mask_sensitivity.csv", openstax_minimum_masks())
