"""Independent checks from physical intervals, a generic cardinality search and ternary words."""
import argparse
import csv
import json
from functools import lru_cache
from itertools import combinations, product

from audit import decide, diagnose, ean13, rollback_optimum
from experiment import ROOT


def direct_rows(d, k, g):
    """Each possible stale segment and physical erasure leaves a set of usable positions."""
    rows = set()
    for start in range(len(d)):
        for end in range(start+k, len(d)+1):
            for glare in range(1, 97-g):
                mask = sum(1 << j for j in range(start, end) if not glare <= d[j] < glare+g)
                rows.add(mask)
    minimal = []
    for r in sorted(rows, key=int.bit_count):
        if not any((prev & r) == prev for prev in minimal):
            minimal.append(r)
    return minimal


def possible(rows, q, size, m):
    """Exact independent decision search for a multicover of size at most 'size'."""
    @lru_cache(None)
    def search(available, chosen):
        room = size - chosen.bit_count()
        if room < 0:
            return False
        demands = []
        forced = 0
        for row in rows:
            need = q-(row & chosen).bit_count()
            if need <= 0:
                continue
            left = row & available
            n = left.bit_count()
            if min(room, n) < need:
                return False
            if n == need:
                forced |= left
            demands.append((n-need, -need, left))
        if not demands:
            return True
        if forced:
            return search(available ^ forced, chosen | forced)
        used = bound = 0
        for _, neg, left in sorted(demands):
            if not left & used:
                bound -= neg
                used |= left
        if bound > room:
            return False
        target = min(demands)[2]
        bit = target & -target
        return search(available ^ bit, chosen | bit) or search(available ^ bit, chosen)
    return search((1 << m)-1, 0)


def check_records():
    with (ROOT/"results"/"masks.csv").open(newline="") as f:
        records = list(csv.DictReader(f))
    counts = {"vacuous":0, "feasible":0, "infeasible":0}
    cached = {}
    for r in records:
        a,b = map(ean13,(r["old"],r["new"]))
        d = tuple(j for j in range(1,96) if a[j-1] != b[j-1])
        k,g,s,f = map(int,(r["k"],r["g"],r["s"],r["f"]))
        q = s+2*f+1
        key = (d,k,g)
        if k == len(d):
            alternative = rollback_optimum(d,g,q)
            assert (alternative is None) == (r["status"] == "infeasible")
            if alternative is not None:
                assert len(alternative) == int(r["n"])
        if len(d) < k:
            assert r["status"] == "vacuous"
        else:
            if key not in cached:
                cached[key] = direct_rows(d,k,g)
            rows = cached[key]
            if min(x.bit_count() for x in rows) < q:
                assert r["status"] == "infeasible"
            else:
                assert r["status"] == "feasible"
                indices = list(map(int,r["probes"].split()))
                selected = sum(1<<d.index(x) for x in indices)
                assert selected.bit_count() == int(r["n"])
                assert min((selected & x).bit_count() for x in rows) >= q
                assert not possible(rows,q,len(indices)-1,len(d))
        counts[r["status"]] += 1
    return counts


def decoder_check():
    count = 0
    for m in range(1,8):
        for k in range(1,m+2):
            patterns = [set(range(i,j)) for i in range(m) for j in range(i+k,m+1)]
            for reads in product((0,1,None), repeat=m):
                fresh = sum(x == 1 for x in reads)
                stale = min((sum(x != (i in band) for i,x in enumerate(reads) if x is not None)
                             for band in patterns),default=float("inf"))
                for f in (0,1):
                    assert diagnose(reads,k,f) == (fresh <= f, stale <= f)
                    count += 1
    return count


def channel_check(strips=1, extra_probes=()):
    """Generate the two received-word sets literally, independent of any distance formula."""
    count = 0
    for d in ((1,2,3,4,5), (1,3,4,7,9)):
        positions = sorted(set(d).union(extra_probes))
        for b in range(len(positions)+1):
            for mask in combinations(positions,b):
                if extra_probes and not any(x in mask for x in extra_probes):
                    continue
                for k,g,s,f in ((2,0,0,0),(3,2,0,0),(4,2,0,1),(4,1,1,0)):
                    bands = [set(d[i:j]) for i in range(len(d)) for j in range(i+k,len(d)+1)]
                    intervals = {frozenset(x for x in mask if j <= x < j+g)
                                 for j in range(1,11)}
                    unions = {frozenset()}
                    for _ in range(strips):
                        unions = {u | v for u in unions for v in intervals}
                    for reads in product((0,1,None),repeat=b):
                        erased = {x for x,v in zip(mask,reads) if v is None}
                        ok = any(len(erased-u) <= s for u in unions)
                        def compatible(band):
                            return ok and sum(v != (x in band) for x,v in zip(mask,reads)
                                              if v is not None) <= f
                        expected = compatible(set()), any(compatible(B) for B in bands)
                        assert decide(d,mask,reads,k,g,s,f,strips) == expected
                        count += 1
    return count


def unchanged_probe_check():
    """Test the reviewer's example and enumerate words with an unchanged probe."""
    d, mask = (1,), (1,2)
    assert decide(d,mask,(0,1),1,0,0,1) == (True, False)
    assert decide(d,mask,(1,1),1,0,0,1) == (False, True)
    assert decide(d,mask,(0,None),1,0,0,0) == (False, False)
    assert decide(d,mask,(0,None),1,0,1,0) == (True, False)
    return channel_check(extra_probes=(6,)) + channel_check(2,extra_probes=(6,))


def rollback_check():
    """Check every nonempty geometry in eight cells by direct subset enumeration."""
    count = 0
    for m in range(1,9):
        for d in combinations(range(1,9),m):
            for g in range(5):
                minima = {}
                for b in range(m+1):
                    for mask in combinations(d,b):
                        guaranteed = min(sum(not start <= x < start+g for x in mask)
                                         for start in range(1,10))
                        for q in range(1,guaranteed+1):
                            minima.setdefault(q,b)
                for q in range(1,m+2):
                    answer = rollback_optimum(d,g,q)
                    assert (len(answer) if answer is not None else None) == minima.get(q)
                    if answer is not None:
                        assert all(sum(not start <= x < start+g for x in answer) >= q
                                   for start in range(1,10))
                    count += 1
    return count


def check_holdout_masks():
    """Certify every reported mask for Princeton's clipped-eight optical holdout."""
    with (ROOT/"data"/"princeton_paperbacks.csv").open(newline="") as stream:
        ids = [row["isbn"] for row in csv.DictReader(stream)]
    assert len(set(ids)) == len(ids) == 47
    expected = set(combinations(ids, 2))
    checked = set()
    counts = {"optimal": 0, "infeasible": 0}
    with (ROOT/"results"/"optical_holdout_masks.csv").open(newline="") as stream:
        for record in csv.DictReader(stream):
            pair = record["left_isbn"], record["right_isbn"]
            assert pair in expected and pair not in checked, pair
            checked.add(pair)
            old, target = map(ean13, pair)
            d = tuple(i for i, (x,y) in enumerate(zip(old,target), 1) if x != y)
            k = min(8, len(d))
            assert k == int(record["k"]) and len(d) == int(record["changes"]), pair
            rows = direct_rows(d, k, 3)
            if min(row.bit_count() for row in rows) < 4:
                assert record["feasible"] == "0" and not record["probes"], pair
                counts["infeasible"] += 1
                continue
            assert record["feasible"] == "1", pair
            probes = tuple(map(int, record["probes"].split()))
            assert len(probes) == len(set(probes)) and set(probes).issubset(d), pair
            mask = sum(1 << d.index(x) for x in probes)
            assert all((mask & row).bit_count() >= 4 for row in rows), pair
            assert not possible(rows, 4, len(probes)-1, len(d)), pair
            counts["optimal"] += 1
    assert checked == expected
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-holdout", action="store_true",
                        help="check Princeton optical holdout masks and exit")
    if parser.parse_args().verify_holdout:
        print(check_holdout_masks())
        raise SystemExit(0)
    summary = {"records":check_records(), "ternary_cost_checks":decoder_check(),
               "full_channel_checks":channel_check(),
               "two_strip_channel_checks":channel_check(2),
               "unchanged_probe_channel_checks":unchanged_probe_check(),
               "small_rollback_checks":rollback_check()}
    (ROOT/"results"/"verification.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(summary)
