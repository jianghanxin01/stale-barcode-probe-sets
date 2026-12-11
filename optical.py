"""Synthetic one-dimensional optical stress test. No sensor measurements are used."""
import csv
import json
import math
import random
from collections import defaultdict
from typing import NamedTuple

from audit import changes, decide, ean13, erasures_allowed
from experiment import ROOT, write_rows


SETTINGS = ((0.7, 0.15), (1.1, 0.35), (1.5, 0.65))


class Case(NamedTuple):
    old: str
    target: str
    changed: tuple
    sparse: tuple
    k: int
    g: int
    s: int
    f: int


class Line(NamedTuple):
    case: Case
    stale: bool
    truth: list
    intensities: dict
    disturbed: set


def signal(bits, coordinate, aperture):
    """Mean bar occupancy in a box aperture centered at a coordinate (cell j is [j-1,j])."""
    left, right = coordinate-aperture/2, coordinate+aperture/2
    mass = 0.0
    for j in range(math.floor(left),math.ceil(right)):
        if 0 <= j < len(bits) and bits[j] == "1":
            mass += max(0,min(j+1,right)-max(j,left))
    return mass/aperture


def optical_cases():
    with (ROOT / "results" / "masks.csv").open(newline="") as stream:
        records = [r for r in csv.DictReader(stream) if r["rule"] == "clipped" and
                   r["cap"] == "8" and r["group"] == "catalog" and r["status"] == "feasible"]
    cases = []
    for r in records:
        old, target = ean13(r["old"]), ean13(r["new"])
        mask = tuple(map(int, r["probes"].split()))
        cases.append(Case(old, target, changes(old, target), mask,
                          *(int(r[x]) for x in ("k", "g", "s", "f"))))
    return cases


def scanlines(cases, aperture, shift_bound, rng):
    """The shared analog draws for all readers, in Table 4 simulation order."""
    for case in cases:
        d = case.changed
        for stale in (False, True):
            for _ in range(4):
                truth = list(case.target)
                if stale:
                    length = rng.randint(case.k, len(d))
                    start = rng.randint(0, len(d)-length)
                    for x in d[start:start+length]:
                        truth[x-1] = case.old[x-1]
                shift = rng.uniform(-shift_bound, shift_bound)
                glare = rng.randint(1, 96-case.g)
                isolated = rng.choice(d)
                disturbed = {x for x in d if glare <= x < glare+case.g or x == isolated}
                values = {}
                for x in d:
                    value = signal(truth, x-0.5+shift, aperture)
                    if x in disturbed:
                        value = 0.5
                    values[x] = value + rng.gauss(0, 0.06)
                yield Line(case, stale, truth, values, disturbed)


def relative_readings(line, mask, half_width, neutral=0.5):
    """Apply a symmetric dead band (0 means forced binary) and compare with target."""
    reads = []
    for x in mask:
        value = line.intensities[x]
        if neutral != 0.5 and x in line.disturbed:
            value += neutral - 0.5
        if half_width == 0:
            hard = int(value >= 0.5)
        elif value < 0.5 - half_width:
            hard = 0
        elif value > 0.5 + half_width:
            hard = 1
        else:
            reads.append(None)
            continue
        reads.append(int(hard != int(line.case.target[x-1])))
    return reads


def evaluate(line, mask, half_width, neutral=0.5):
    case = line.case
    reads = relative_readings(line, mask, half_width, neutral)
    erased = [x for x, value in zip(mask, reads) if value is None]
    flips = sum(value is not None and value != int(line.truth[x-1] != case.target[x-1])
                for x, value in zip(mask, reads))
    erasure_ok = erasures_allowed(erased, case.g, case.s)
    hard_ok = flips <= case.f
    states = decide(case.changed, mask, reads, case.k, case.g, case.s, case.f)
    assert not (erasure_ok and hard_ok) or states == (not line.stale, line.stale)
    return states, erasure_ok, hard_ok


def simulate():
    cases = optical_cases()
    rng = random.Random(57127)
    stats = defaultdict(lambda:dict(n=0,in_model=0,correct=0,ambiguous=0,inconsistent=0,wrong=0))
    for aperture, shift_bound in SETTINGS:
        for line in scanlines(cases, aperture, shift_bound, rng):
            for name, mask, half_width in (("optimal", line.case.sparse, 0.15),
                                           ("all_changed", line.case.changed, 0.15),
                                           ("forced_binary", line.case.sparse, 0)):
                states, erasure_ok, hard_ok = evaluate(line, mask, half_width)
                correct = states == (not line.stale, line.stale)
                counter = stats[aperture, shift_bound, name, "stale" if line.stale else "fresh"]
                counter["n"] += 1
                counter["in_model"] += int(erasure_ok and hard_ok)
                key = ("correct" if correct else "ambiguous" if all(states)
                       else "inconsistent" if not any(states) else "wrong")
                counter[key] += 1
    records = [dict(aperture=a,shift_bound=b,mask=mask,truth=truth,**counts)
               for (a,b,mask,truth),counts in stats.items()]
    write_rows("optical.csv",records)
    print(json.dumps(records,indent=1))


if __name__ == "__main__":
    simulate()
