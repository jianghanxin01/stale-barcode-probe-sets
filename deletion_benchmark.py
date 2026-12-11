"""Compare mask-design methods on the clipped six-change catalogue policy.

Run after experiment.py. Design times are wall-clock seconds for all 406
ordered-as-listed ISBN pairs, with precomputed geometries and no file I/O.
"""
import csv
import platform
import random
from itertools import combinations
from pathlib import Path
from statistics import median
from time import perf_counter_ns

from audit import allowed_patterns, changes, density, ean13, margin, optimum
from experiment import ROOT, read_rows, write_rows


WIDTH = 3
DEMAND = 2
METHODS = ("all_changed", "forward", "forward_reverse", "plus16", "exact")
REPEATS = 9


def prune(points, k, order):
    selected = set(points)
    for position in order:
        selected.remove(position)
        if margin(points, selected, k, WIDTH) < DEMAND:
            selected.add(position)
    return tuple(sorted(selected))


def design(method, old, new, points, k):
    if method == "exact":
        return optimum(points, k, WIDTH, DEMAND)
    if k - min(k, density(points, WIDTH)) < DEMAND:
        return None
    if method == "all_changed":
        return points

    best = prune(points, k, points)
    if method == "forward":
        return best
    reverse = prune(points, k, reversed(points))
    if len(reverse) < len(best):
        best = reverse
    if method == "plus16":
        generator = random.Random(old + ":" + new)
        for _ in range(16):
            order = generator.sample(points, len(points))
            candidate = prune(points, k, order)
            if len(candidate) < len(best):
                best = candidate
    return best


def processor_name():
    try:
        cpuinfo = Path("/proc/cpuinfo").read_text().splitlines()
    except OSError:
        return platform.processor() or platform.machine()
    for line in cpuinfo:
        if line.startswith("model name"):
            return line.split(":", 1)[1].strip()
    return platform.processor() or platform.machine()


def main():
    records = read_rows("catalog.csv")
    symbols = [(r["isbn"], ean13(r["isbn"])) for r in records]
    cases = []
    for (old, first), (new, second) in combinations(symbols, 2):
        points = changes(first, second)
        cases.append((old, new, points, min(6, len(points))))
    with (ROOT / "results" / "masks.csv").open(newline="", encoding="utf8") as stream:
        reference = {(r["old"], r["new"]): r for r in csv.DictReader(stream)
                     if (r["group"], r["rule"], r["cap"], r["g"], r["s"], r["f"])
                     == ("catalog", "clipped", "6", "3", "1", "0")}
    assert len(cases) == len(reference) == 406

    timings = {method: [] for method in METHODS}
    masks = {}
    trial_rows = []
    machine = processor_name()
    for trial in range(REPEATS):
        offset = trial % len(METHODS)
        for method in METHODS[offset:] + METHODS[:offset]:
            # Each method starts with an empty pattern cache. Equal geometries
            # may share the exact solver's pattern tables within this batch.
            allowed_patterns.cache_clear()
            start = perf_counter_ns()
            output = [design(method, *case) for case in cases]
            seconds = (perf_counter_ns() - start) / 1e9
            if method in masks:
                assert output == masks[method]
            masks[method] = output
            timings[method].append(seconds)
            trial_rows.append(dict(trial=trial + 1, method=method,
                                   seconds=seconds, python=platform.python_version(),
                                   system=platform.system(), cpu=machine))

    method_rows = []
    pair_rows = []
    for method in METHODS:
        gaps = []
        for case, chosen, optimal in zip(cases, masks[method], masks["exact"]):
            old, new, points, k = case
            ref = reference[old, new]
            assert ref["status"] == "feasible"
            assert chosen is not None and optimal is not None
            assert margin(points, chosen, k, WIDTH) >= DEMAND
            assert len(optimal) == int(ref["n"])
            if method == "forward":
                assert len(chosen) == int(ref["delete_n"])
            gap = len(chosen) - len(optimal)
            assert gap >= 0
            gaps.append(gap)
            pair_rows.append(dict(old=old, new=new, k=k, method=method,
                                  probes=" ".join(map(str, chosen)), size=len(chosen),
                                  optimum=len(optimal), excess=gap))
        method_rows.append(dict(method=method, pairs=len(cases),
                                total_probes=sum(map(len, masks[method])),
                                total_excess=sum(gaps), suboptimal_pairs=sum(g > 0 for g in gaps),
                                max_excess=max(gaps), median_seconds=median(timings[method]),
                                certifies_minimum=int(method == "exact")))
    write_rows("deletion_masks.csv", pair_rows)
    write_rows("deletion_summary.csv", method_rows)
    write_rows("deletion_timings.csv", trial_rows)
    for row in method_rows:
        print(row)


if __name__ == "__main__":
    main()
