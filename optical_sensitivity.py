"""Coverage, selective risk, matched-budget binary comparison and budget diagnostics."""
import random
from collections import Counter
from pathlib import Path
import csv

from optical import SETTINGS, evaluate, optical_cases, scanlines


# The primary seed reproduces Table 4; four further seeds repeat the same design.
SEEDS = (57127, 57128, 57129, 57130, 57131)
# Half-widths of symmetric gray-level erasure bands. Zero requests binary thresholding.
GRID = tuple(h / 100 for h in range(0, 26))
OUT = Path(__file__).resolve().parent / "results"


def score_line(line, half_width, neutral=0.5):
    states, erasure_ok, hard_ok = evaluate(line, line.case.sparse, half_width, neutral)
    assert not all(states)  # These masks are decisive for the design channel.
    fresh, stale = states
    return dict(n=1, n_fresh=int(not line.stale), n_stale=int(line.stale),
                accepted=int(any(states)), re_read=int(not any(states)),
                false_accept=int(line.stale and fresh), false_reject=int(not line.stale and stale),
                within_budget=int(erasure_ok and hard_ok),
                erasure_only=int(not erasure_ok and hard_ok),
                hard_only=int(erasure_ok and not hard_ok),
                both_exceeded=int(not erasure_ok and not hard_ok))


def summary(counter):
    accepted = counter["accepted"]
    errors = counter["false_accept"] + counter["false_reject"]
    return dict(counter, coverage=accepted / counter["n"],
                selective_risk=errors / accepted if accepted else "")


def write(name, rows):
    with (OUT / name).open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def strongest_lines(cases, seed):
    # Consume the earlier settings' draws so the primary cohort exactly matches Table 4.
    rng = random.Random(seed)
    for aperture, shift_bound in SETTINGS[:-1]:
        for _ in scanlines(cases, aperture, shift_bound, rng):
            pass
    return list(scanlines(cases, *SETTINGS[-1], rng))


def matched_binary_risks(lines):
    """Risk at each attainable acceptance quota, highest minimum intensity margin first."""
    candidates = []
    for index, line in enumerate(lines):
        outcome = score_line(line, 0)
        if outcome["accepted"]:
            score = min(abs(line.intensities[x]-0.5) for x in line.case.sparse)
            candidates.append((-score, index, outcome))
    # The line index breaks ties. No ground-truth information enters the ranking.
    candidates.sort(key=lambda obs: (obs[0], obs[1]))
    counts = [(0, 0)]
    fa, fr = 0, 0
    for _, _, outcome in candidates:
        fa += outcome["false_accept"]
        fr += outcome["false_reject"]
        counts.append((fa, fr))
    return counts


def experiment():
    OUT.mkdir(exist_ok=True)
    cases = optical_cases()
    sweep, reflectance = [], []
    for seed in SEEDS:
        lines = strongest_lines(cases, seed)
        match = matched_binary_risks(lines)
        for half_width in GRID:
            counts = Counter()
            for line in lines:
                counts.update(score_line(line, half_width))
            result = summary(counts)
            quota = result["accepted"]
            # The binary decoder can already refuse a line before confidence ranking.
            if quota < len(match):
                fa, fr = match[quota]
                matched_risk = (fa + fr) / quota if quota else ""
            else:
                fa, fr, matched_risk = "", "", ""
            sweep.append(dict(seed=seed, half_width=half_width, **result,
                              matched_binary_fa=fa, matched_binary_fr=fr,
                              matched_binary_risk=matched_risk))
        for neutral in (0.35, 0.5, 0.65):
            for half_width in (0, 0.15):
                counts = Counter()
                for line in lines:
                    counts.update(score_line(line, half_width, neutral))
                reflectance.append(dict(seed=seed, disturbed_intensity=neutral,
                                        half_width=half_width, **summary(counts)))
    write("optical_risk_coverage.csv", sweep)
    write("optical_reflectance.csv", reflectance)


if __name__ == "__main__":
    experiment()
