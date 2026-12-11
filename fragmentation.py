"""Compare erasure geometries of equal total width on the two published ISBN panels."""
from functools import lru_cache
from statistics import mean

from audit import changes, ean13, optimum
from experiment import pairs, write_rows
from verify import possible


@lru_cache(maxsize=8192)
def literal_survivors(window, width, strips):
    """Enumerate physical starts and unions on this window, retaining minimal survivors."""
    all_bits = (1 << len(window)) - 1
    single = {sum(1 << j for j,x in enumerate(window) if start <= x < start+width)
              for start in range(1,97-width)}
    unions = {0}
    for _ in range(strips):
        unions = {u | v for u in unions for v in single}
    minimal = []
    for row in sorted((all_bits ^ u for u in unions), key=int.bit_count):
        if not any(prev & row == prev for prev in minimal):
            minimal.append(row)
    return tuple(minimal)


def verify_mask(d,k,width,strips,q,mask):
    rows = {row << i for i in range(len(d)-k+1)
            for row in literal_survivors(d[i:i+k],width,strips)}
    if mask is None:
        assert min(r.bit_count() for r in rows) < q
        return
    bits = sum(1 << d.index(x) for x in mask)
    assert min((bits&r).bit_count() for r in rows) >= q
    assert not possible(rows,q,len(mask)-1,len(d))


def run():
    records, summaries = [], []
    for strips,width in ((1,6),(2,3),(6,1)):
        for q in (2,4):
            for group,a,b in pairs():
                d = changes(ean13(a),ean13(b))
                k = min(len(d),8)
                mask = optimum(d,k,width,q,strips)
                verify_mask(d,k,width,strips,q,mask)
                records.append(dict(group=group,old=a,new=b,k=k,q=q,strips=strips,width=width,
                                    changed=len(d),minimum="" if mask is None else len(mask),
                                    probes="" if mask is None else " ".join(map(str,mask))))
            for group in ("catalog","format"):
                rows = [r for r in records if (r["strips"],r["q"],r["group"])==(strips,q,group)]
                good = [r["minimum"] for r in rows if r["minimum"] != ""]
                summaries.append(dict(group=group,strips=strips,width=width,q=q,pairs=len(rows),
                                      feasible=len(good),mean=round(mean(good),3) if good else "",
                                      within_eight=sum(n<=8 for n in good)))
    write_rows("fragment_masks.csv",records)
    write_rows("fragment_summary.csv",summaries)
    return summaries


if __name__=="__main__":
    for row in run():
        print(row)
