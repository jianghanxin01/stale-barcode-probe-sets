"""Compare the two nested OpenStax lists under the clipped six-change policy."""
import argparse
from itertools import combinations

from audit import changes, ean13, optimum
from experiment import read_rows, write_rows


def analyse(verify=False):
    original = [row["isbn"] for row in read_rows("catalog.csv")]
    expanded = [row["isbn"] for row in read_rows("catalog_expanded.csv")]
    primary = set(original)
    assert len(original) == len(primary) == 29
    assert len(expanded) == len(set(expanded)) == 50 and primary < set(expanded)
    words = {isbn: ean13(isbn) for isbn in expanded}
    pairs = []
    checked = set()
    for isbn1, isbn2 in combinations(expanded, 2):
        points = changes(words[isbn1], words[isbn2])
        k = min(6, len(points))
        mask = optimum(points, k, width=3, q=2)
        if mask is None:
            raise ValueError(f"Unexpected infeasible transition: {isbn1}, {isbn2}")
        if verify and points not in checked:
            from verify import direct_rows, possible
            constraints = direct_rows(points, k, 3)
            picked = sum(1 << i for i, x in enumerate(points) if x in mask)
            assert all((picked & row).bit_count() >= 2 for row in constraints)
            assert not possible(constraints, 2, len(mask)-1, len(points))
            checked.add(points)
        prefix = next(i for i, (a, b) in enumerate(zip(isbn1, isbn2)) if a != b)
        pairs.append(dict(
            isbn1=isbn1, isbn2=isbn2, original_pair=int(isbn1 in primary and isbn2 in primary),
            common_prefix_digits=prefix, first_change=points[0], last_change=points[-1],
            changed_modules=len(points), effective_k=k, optimal_probes=len(mask),
            mask=" ".join(map(str, mask)),
        ))
    write_rows("catalogue_sensitivity_pairs.csv", pairs)
    summaries = []
    for panel, group in (
        ("original_29", [r for r in pairs if r["original_pair"]]),
        ("expanded_50", pairs),
        ("added_pairs", [r for r in pairs if not r["original_pair"]]),
    ):
        same = [r for r in group if r["common_prefix_digits"] >= 10]
        different = [r for r in group if r["common_prefix_digits"] < 10]
        for stratum, rows in (("all", group), ("same_first_10", same), ("different_first_10", different)):
            changes_total = sum(r["changed_modules"] for r in rows)
            probes_total = sum(r["optimal_probes"] for r in rows)
            summaries.append(dict(
                panel=panel, stratum=stratum, pairs=len(rows), changed_modules=changes_total,
                optimal_probes=probes_total, mean_changes=round(changes_total/len(rows), 6),
                mean_optimal=round(probes_total/len(rows), 6),
                first_change_at_least_73=sum(r["first_change"] >= 73 for r in rows),
            ))
    write_rows("catalogue_sensitivity_summary.csv", summaries)
    return summaries


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="also check each geometry by independent cardinality search")
    for row in analyse(parser.parse_args().verify):
        print(row)
