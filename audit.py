"""Exact transition-specific optical audits. Coordinates in the public API start at 1."""
from functools import lru_cache


LEFT = ("0001101", "0011001", "0010011", "0111101", "0100011",
        "0110001", "0101111", "0111011", "0110111", "0001011")
PARITY = ("LLLLLL", "LLGLGG", "LLGGLG", "LLGGGL", "LGLLGG",
          "LGGLLG", "LGGGLL", "LGLGLG", "LGLGGL", "LGGLGL")


def ean13(isbn):
    digits = [int(c) for c in isbn]
    if len(digits) != 13 or sum(v * (1 if i % 2 == 0 else 3)
                                for i, v in enumerate(digits)) % 10:
        raise ValueError(f"Invalid EAN-13: {isbn}")
    right = [word.translate(str.maketrans("01", "10")) for word in LEFT]
    left_half = "".join(LEFT[d] if p == "L" else right[d][::-1]
                        for d, p in zip(digits[1:7], PARITY[digits[0]]))
    return "101" + left_half + "01010" + "".join(right[d] for d in digits[7:]) + "101"


def changes(old, new):
    return tuple(i for i, (x, y) in enumerate(zip(old, new), 1) if x != y)


def density(points, width):
    start = best = 0
    for end, x in enumerate(points):
        while start <= end and x - points[start] >= width:
            start += 1
        best = max(best, end - start + 1)
    return best


def covered(points, width, strips=1):
    """Maximum number of sorted points in a union of at most 'strips' equal-width intervals."""
    if not points or width == 0 or strips == 0:
        return 0
    if strips == 1:
        return density(points, width)
    left = 0
    starts = []
    for x in points:
        while x - points[left] >= width:
            left += 1
        starts.append(left)
    previous = [0] * (len(points)+1)
    for _ in range(min(strips, len(points))):
        current = [0]
        for j, first in enumerate(starts, 1):
            current.append(max(current[-1], j-first+previous[first]))
        previous = current
    return previous[-1]


@lru_cache(maxsize=2048)
def allowed_patterns(relative, width, q, strips=1):
    """An initial (leftmost) changed module occupies the high-order bit."""
    result = []
    k = len(relative)
    for mask in range(1 << k):
        points = [x for j, x in enumerate(relative) if (mask >> (k-1-j)) & 1]
        result.append(len(points) - covered(points, width, strips) >= q)
    return result


def optimum(points, k, width, q, strips=1):
    """Return a minimum mask, None if infeasible, or () if no stale band qualifies."""
    m = len(points)
    if m < k:
        return ()
    if strips == 1:
        worst = min(k, density(points, width))
    else:
        worst = max(covered(points[i:i+k], width, strips) for i in range(m-k+1))
    if k - worst < q:
        return None
    memory = (1 << (k-1)) - 1
    costs = {0: 0}
    parents = []
    for end in range(m):
        valid = None
        if end >= k-1:
            window = points[end-k+1:end+1]
            relative = tuple(x-window[0] for x in window)
            valid = allowed_patterns(relative, width, q, strips)
        next_cost, parent = {}, {}
        for state, cost in costs.items():
            for bit in (0, 1):
                extended = (state << 1) | bit
                if valid is not None and not valid[extended]:
                    continue
                new_state = extended & memory
                if cost + bit < next_cost.get(new_state, m+1):
                    next_cost[new_state] = cost + bit
                    parent[new_state] = (state, bit)
        costs = next_cost
        parents.append(parent)
    state = min(costs, key=costs.get)
    chosen = []
    for i in reversed(range(m)):
        state, bit = parents[i][state]
        if bit:
            chosen.append(points[i])
    return tuple(reversed(chosen))


def margin(points, mask, k, width, strips=1):
    """Minimum surviving witnesses, before isolated erasures."""
    chosen = set(mask)
    if len(points) < k:
        raise ValueError("No qualifying stale band")
    result = k
    for i in range(len(points)-k+1):
        hits = [x for x in points[i:i+k] if x in chosen]
        result = min(result, len(hits) - covered(hits, width, strips))
    return result


def rollback_optimum(points, width, q):
    """Minimum mask when only a complete rollback qualifies (k=m)."""
    if not width:
        return tuple(points[:q]) if len(points) >= q else None
    def pick(capacity):
        kept = []
        for x in points:
            if len(kept) < capacity or x-kept[-capacity] >= width:
                kept.append(x)
                if len(kept) == q+capacity:
                    return tuple(kept)
        return None
    # On a feasible instance the union of the first and last q points suffices.
    lo, hi = 1, min(q, len(points) - q)
    result = None
    while lo <= hi:
        capacity = (lo+hi)//2
        picked = pick(capacity)
        if picked is None:
            lo = capacity+1
        else:
            result = picked
            hi = capacity-1
    return result


def diagnose(relative_reads, k, errors):
    """0 agrees with target, 1 disagrees, None denotes unobserved or erased.
    Input contains one entry per changed position, in order.
    Returns compatible labels for the observed hard values, conditional on erasure admissibility.
    """
    fresh_cost = sum(v == 1 for v in relative_reads)
    prefix = [0]
    for value in relative_reads:
        delta = 0 if value is None else (1 if value == 0 else -1)
        prefix.append(prefix[-1] + delta)
    best_prefix = 0
    stale_cost = float("inf")
    for end in range(k, len(prefix)):
        best_prefix = max(best_prefix, prefix[end-k])
        stale_cost = min(stale_cost, fresh_cost + prefix[end] - best_prefix)
    return (fresh_cost <= errors, stale_cost <= errors)


def erasures_allowed(erased, width, singles, strips=1):
    erased = sorted(erased)
    return len(erased) - covered(erased, width, strips) <= singles


def decide(points, probes, readings, k, width, singles, errors, strips=1):
    """Decode relative trits at distinct probes, which may include unchanged modules.

    A hard 0 agrees with the target, a hard 1 disagrees, and None is erased.
    Every erased probe uses the erasure budget. A hard disagreement outside
    the sorted changed positions costs one error under both hypotheses.
    """
    if len(probes) != len(readings):
        raise ValueError("One trit per probe is required")
    if not erasures_allowed([x for x, v in zip(probes, readings) if v is None],
                            width, singles, strips):
        return (False, False)
    known = dict(zip(probes, readings))
    changed_reads = [known.pop(x, None) for x in points]
    common_mismatches = sum(v == 1 for v in known.values())
    return diagnose(changed_reads, k, errors - common_mismatches)
