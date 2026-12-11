# Minimum Optical Probe Sets for Detecting Stale Barcode Bands on Electronic Shelf Labels

**Hanxin Jiang and Zehui Shao** · Supplementary Material S1 · 10 December 2026

When an electronic shelf label changes from one barcode to another, a contiguous band can retain the old pattern. Given the two registered patterns, this repository computes the fewest module positions an optical reader must sample to distinguish a correct update from a qualifying stale band under specified erasure and hard-error budgets. The ISBNs come from published book catalogues. The update pairs are possible reassignments, and the faults and optical scanlines are simulated.

## Reproduce the main benchmark

Run the following commands from the directory containing this README and `audit.py`. Python 3.10 or later is sufficient. The experiments and the independent mask verifier use only the standard library. Use ordinary Python execution with assertions enabled.

```bash
python experiment.py
python verify.py
```

The first command writes the [per-transition masks](results/masks.csv) and [policy summaries](results/summary.csv). The second checks each reported minimum against independently enumerated stale-band and strip constraints. For a feasible instance, it validates the supplied mask and rules out any mask with one fewer probe.

The [expected verification totals](results/verification.json) cover 4,200 records across ten policies.

| Status | Records | Meaning |
| --- | ---: | --- |
| Feasible | 2,798 | A qualifying stale band exists, and a fixed probe set can distinguish every such band from a correct update. |
| Infeasible | 778 | An admissible stale band can evade detection even when all changed positions are probed. |
| Vacuous | 624 | The update has fewer changed positions than the policy requires for a qualifying stale band. |

The Princeton optical holdout has a separate check. With the supplied [holdout masks](results/optical_holdout_masks.csv), run `python verify.py --verify-holdout`. The expected output is `{'optimal': 1067, 'infeasible': 14}`.

## Try the five-probe example

The update from *Algebra and Trigonometry* to *College Physics for AP Courses* changes ten EAN-13 modules. A stale band qualifies if it contains at least six changes. With one unreadable strip of width three, one additional erasure and zero hard errors, each candidate band must retain two probed changes after the strip is removed. Run this example in Python from the repository root.

```python
from audit import changes, ean13, margin, optimum

old = ean13("9781938168376")
requested = ean13("9781938168932")
points = changes(old, requested)
mask = optimum(points, k=6, width=3, q=2)
print(mask)                              # (74, 77, 84, 87, 90)
print(margin(points, mask, k=6, width=3))  # 2
```

Coordinates are one-based physical module positions. Moving the probe at 87 to 88 leaves only one surviving witness in the worst case. The additional erasure can then hide it. [Figure 2 shows both five-probe designs.](figures/example.pdf)

## Reproduce individual results

The repository includes the generated [tables and mask files](results/) and [vector figures](figures/). Scripts that regenerate a result write to its existing path. For a full rebuild, run the main benchmark above, then the commands below in order.

| Paper result | Command | Output to inspect |
| --- | --- | --- |
| Table 3 and Figure 4, equal total erasure width split across strips | `python fragmentation.py` | [Feasibility and eight-probe counts](results/fragment_summary.csv) |
| Forward-direction simulated scans | `python optical.py` | [Counts by reader, setting and true state](results/optical.csv) |
| Table 6, expanded OpenStax catalogue | `python catalogue_sensitivity.py --verify` | [Catalogue comparison](results/catalogue_sensitivity_summary.csv) |
| Table 6, Princeton six-change policy | `python princeton_panel.py` | [Princeton probe counts](results/princeton_summary.csv) |
| Table 7, exact optimization and deletion heuristics | `python deletion_benchmark.py` | [Probe counts](results/deletion_summary.csv) and [timing trials](results/deletion_timings.csv) |
| Optical threshold and reflectance sensitivity | `python optical_sensitivity.py` | [Risk and coverage](results/optical_risk_coverage.csv) and [reflectance sweep](results/optical_reflectance.csv) |
| Table 4, Figure 5 and Table 5(a), bidirectional scans and transfer to Princeton | `python optical_comparison.py` | [OpenStax decisions](results/optical_directional.csv), [matched decisions](results/optical_matched.csv) and [Princeton transfer](results/optical_transfer.csv) |
| Table 5(b) and sensitivity to the choice of minimum mask | `python optical_stratification.py` | [Counts by true state](results/optical_holdout_by_truth.csv) and [alternative masks compared](results/optical_mask_sensitivity.csv) |
| Independent check of regenerated eight-change Princeton masks | `python verify.py --verify-holdout` | Prints the optimal and infeasible counts |
| Figure 5, risk–coverage curves | `python risk_figure.py` | [TikZ source](figures/risk_coverage.tex) |

As a cross-check for Table 3, select `group=catalog` and `q=2` in the fragmentation summary. Under the clipped eight-change policy, one six-module strip allows a decisive audit on 395 of 406 pairs, including 347 with at most eight probes. Two independently placed three-module strips give 331 and 262, respectively.

The optical comparisons use seeds 57127–57131 for OpenStax and 57132–57136 for the Princeton holdout. Coverage is the fraction of scanlines receiving a unique verdict. Selective risk is the fraction of those verdicts that are wrong. Runtime measurements in Table 7 depend on the machine and Python version.

### Optional encoder check and PDF figures

```bash
python -m pip install reportlab==4.4.9
python check_encoder.py
python figures.py
```

The encoder check compares all 95 modules of each of the 117 distinct ISBNs with ReportLab's EAN-13 implementation. The archived [encoder check](results/encoder_check.txt) records the expected count. The figure script regenerates Figures 1–4. To rebuild the [Figure 5 PDF](figures/risk_coverage.pdf), run `python risk_figure.py --pdf` with XeLaTeX, TikZ and the LaTeX `standalone` class installed.

## Catalogue inputs and provenance

| Input | Panel used in the paper | Source |
| --- | --- | --- |
| [OpenStax print ISBNs](data/catalog.csv) | All 29 entries, giving 406 unordered pairs | [OpenStax print list](https://d3bxy9euw4e147.cloudfront.net/oscms-qa/media/documents/print_isbns_2_2.pdf) |
| [OpenStax format pairs](data/formats.csv) | 14 same-title black-and-white/colour print pairs | [OpenStax and Kendall Hunt order form, 1 February 2025, p. 2](https://he.kendallhunt.com/sites/default/files/openstax/OpenStax%20Order%20Form%202_1_2025.pdf) |
| [Expanded OpenStax list](data/catalog_expanded.csv) | 50 distinct print ISBNs, giving 1,225 pairs, including the original 406 | [Expanded print list, pp. 1–2](https://d3bxy9euw4e147.cloudfront.net/oscms-prodcms/media/documents/print_isbns_digital_Gg3TTLj.pdf) |
| [Princeton paperbacks](data/princeton_paperbacks.csv) | 47 titles, giving 1,081 pairs for the separate publisher evaluation | [Princeton University Press, Spring 2026 International Sales Catalogue, “Academic Paperbacks”, printed p. 103](https://press.princeton.edu/sites/default/files/2025-12/Spring%2026%20International%20Sales%20Catalogue%20.pdf#page=107) |

The EAN-13 encoder and probe-design algorithms are in [audit.py](audit.py). The barcode specification used in the supplement is the [GS1 General Specifications, release 24.0](https://www.gs1.ch/sites/default/files/2024-02/GS1%20General%20Specifications%2001_24_0.pdf).
