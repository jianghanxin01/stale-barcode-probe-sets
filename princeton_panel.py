"""Exact checks for the independent Princeton University Press paperback panel.

The source is the Spring 2026 International Sales Catalogue, printed p. 103,
“Academic Paperbacks”. The publisher's PDF page 107 and a distributor copy
(PDF page 105) list the same 47 paperback ISBNs. Read each column from top to
bottom and the columns from left to right. Include every item explicitly marked
Paperback on this one printed page. Exclude ebook entries and the single
Hardback, Political Philosophy (9780691215648). Data contain catalog short titles.

Publisher:
https://press.princeton.edu/sites/default/files/2025-12/Spring%2026%20International%20Sales%20Catalogue%20.pdf#page=107
Distributor:
https://upguk.com/wp-content/uploads/2025/12/PUPS26international.pdf#page=105

Run after extracting the supplement: python princeton_panel.py
"""
import csv
from itertools import combinations
from pathlib import Path

from audit import changes, ean13, optimum
from verify import direct_rows, possible


ROOT = Path(__file__).resolve().parent


def read_table(filename):
    with (ROOT / "data" / filename).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def write_table(filename, rows):
    destination = ROOT / "results"
    destination.mkdir(exist_ok=True)
    with (destination / filename).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run():
    books = read_table("princeton_paperbacks.csv")
    identifiers = [book["isbn"] for book in books]
    assert len(set(identifiers)) == len(identifiers) == 47
    assert "9780691215648" not in identifiers
    openstax = {row["isbn"] for file in ("catalog.csv", "catalog_expanded.csv")
                for row in read_table(file)}
    openstax.update(row[key] for row in read_table("formats.csv") for key in ("mono", "color"))
    assert set(identifiers).isdisjoint(openstax)

    symbols = {isbn: ean13(isbn) for isbn in identifiers}
    pairs = []
    for left, right in combinations(identifiers, 2):
        coords = changes(symbols[left], symbols[right])
        k = min(6, len(coords))
        mask = optimum(coords, k, 3, 2)
        assert mask is not None

        # Enumerate all physical bands/strip starts, then exclude one fewer probe.
        constraints = direct_rows(coords, k, 3)
        mask_bits = sum(1 << coords.index(x) for x in mask)
        assert all((mask_bits & row).bit_count() >= 2 for row in constraints)
        assert not possible(constraints, 2, len(mask) - 1, len(coords))
        pairs.append(dict(left_isbn=left, right_isbn=right, same_prefix10=int(left[:10] == right[:10]),
                          changes=len(coords), k=k, probes=len(mask), mask=" ".join(map(str, mask))))

    summaries = []
    for name, rows in (("all", pairs),
                       ("same_prefix10", [r for r in pairs if r["same_prefix10"]]),
                       ("different_prefix10", [r for r in pairs if not r["same_prefix10"]])):
        probes = sum(row["probes"] for row in rows)
        summaries.append(dict(stratum=name, pairs=len(rows), feasible=len(rows),
                              total_changes=sum(row["changes"] for row in rows),
                              total_probes=probes, mean_probes=f"{probes / len(rows):.6f}"))
    write_table("princeton_pairs.csv", pairs)
    write_table("princeton_summary.csv", summaries)
    return summaries


if __name__ == "__main__":
    for result in run():
        print(result)
