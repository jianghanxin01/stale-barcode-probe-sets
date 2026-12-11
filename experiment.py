"""Run with Python >=3.10 from any directory. All outputs are deterministic."""
import csv
from itertools import combinations
from pathlib import Path
from statistics import mean, median

from audit import changes, density, ean13, margin, optimum


ROOT = Path(__file__).resolve().parent
POLICIES = ((6,0,0,0), (6,3,0,0), (6,3,1,0), (6,3,0,1), (6,3,1,1),
            (4,3,1,1), (8,3,1,1), (8,5,1,1))


def read_rows(name):
    with (ROOT/"data"/name).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def write_rows(name, rows):
    out = ROOT/"results"
    out.mkdir(exist_ok=True)
    with (out/name).open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def pairs():
    codes = [r["isbn"] for r in read_rows("catalog.csv")]
    assert len(codes) == len(set(codes)) == 29
    for x, y in combinations(codes, 2):
        yield "catalog", x, y
    for row in read_rows("formats.csv"):
        yield "format", row["mono"], row["color"]


def uniform(points, size):
    return tuple(points[((2*j+1)*len(points))//(2*size)] for j in range(size))


def deletion(points, k, width, q):
    mask = set(points)
    for x in points:
        mask.remove(x)
        if margin(points, mask, k, width) < q:
            mask.add(x)
    return sorted(mask)


def benchmark():
    rows, summaries = [], []
    settings = [(k,g,s,f,"fixed") for k,g,s,f in POLICIES]
    settings.extend([(6,3,1,0,"clipped"), (8,3,1,1,"clipped")])
    for cap, width, s, f, rule in settings:
        q = 1 + s + 2*f
        for group, old, new in pairs():
            points = changes(ean13(old), ean13(new))
            k = min(cap,len(points)) if rule == "clipped" else cap
            probes = optimum(points, k, width, q)
            status = "vacuous" if len(points) < k else ("infeasible" if probes is None else "feasible")
            row = dict(group=group, old=old, new=new, rule=rule, cap=cap, k=k, g=width, s=s, f=f, m=len(points),
                       density=density(points,width), status=status, n="", probes="", uniform_ok="",
                       delete_n="", minimum_margin="")
            if status == "feasible":
                safe = margin(points, probes, k, width)
                assert safe >= q
                greedy = deletion(points, k, width, q)
                assert len(probes) <= len(greedy)
                row.update(n=len(probes), probes=" ".join(map(str,probes)),
                           uniform_ok=int(margin(points, uniform(points,len(probes)), k, width) >= q),
                           delete_n=len(greedy), minimum_margin=safe)
            rows.append(row)
        for group in ("catalog","format"):
            sample = [r for r in rows if (r["cap"],r["g"],r["s"],r["f"],r["group"],r["rule"]) == (cap,width,s,f,group,rule)]
            feasible = [r for r in sample if r["status"] == "feasible"]
            stats = dict(group=group,rule=rule,cap=cap,g=width,s=s,f=f, pairs=len(sample), feasible=len(feasible),
                         vacuous=sum(r["status"]=="vacuous" for r in sample),
                         impossible=sum(r["status"]=="infeasible" for r in sample))
            for label, values in [
                    ("mean_m",[r["m"] for r in feasible]),("mean_opt",[r["n"] for r in feasible]),
                    ("median_opt",[r["n"] for r in feasible]),
                    ("mean_greedy",[r["delete_n"] for r in feasible])]:
                stats[label] = round((median(values) if label.startswith("median") else mean(values)),3) if values else ""
            stats["uniform_pass"] = sum(r["uniform_ok"] for r in feasible)
            stats["greedy_suboptimal"] = sum(r["delete_n"] > r["n"] for r in feasible)
            stats["savings_vs_changed"] = (round(1-sum(r["n"] for r in feasible)/sum(r["m"] for r in feasible),6)
                                           if feasible else "")
            summaries.append(stats)
    write_rows("masks.csv", rows)
    write_rows("summary.csv", summaries)
    return summaries


if __name__ == "__main__":
    for record in benchmark():
        print(record)
