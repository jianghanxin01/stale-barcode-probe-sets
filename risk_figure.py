"""Draw the two-direction risk--coverage figure from optical_matched.csv.

Run the matched optical experiment before this script. Option --pdf compiles the
same self-contained TikZ fragment to a vector PDF using XeLaTeX and standalone.
"""
import argparse
import csv
from pathlib import Path
import shutil
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parent
PRIMARY_SEED = 57127
DIRECTIONS = ("forward", "reverse")


def read_panels(path):
    panels = {direction: [] for direction in DIRECTIONS}
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if int(row["seed"]) != PRIMARY_SEED:
                continue
            points = {}
            count = int(row["accepted"])
            coverage = 100 * count / int(row["n"])
            for name in ("ternary", "weakest", "residual"):
                if row[name + "_fa"] != "":
                    errors = int(row[name + "_fa"]) + int(row[name + "_fr"])
                    points[name] = (coverage, 100 * errors / count)
            panels[row["direction"]].append((float(row["half_width"]), points))
    for rows in panels.values():
        rows.sort(key=lambda row: row[0])
        if [round(width * 100) for width, _ in rows] != list(range(26)):
            raise ValueError("Expected one row per threshold from 0 to 0.25 for each direction.")
        full = rows[0][1]
        if full["ternary"] != full["weakest"] or full["ternary"] != full["residual"]:
            raise ValueError("The two unrestricted binary rankings must have the same outcome.")
    return panels


def panel(rows, left, title, show_y_labels):
    """Map the two sets of percentages to identical fixed physical scales."""
    width, bottom, height = 119, 29, 103

    def xy(coverage, risk):
        if not (30 <= coverage <= 80 and 0 <= risk <= 2.5):
            raise ValueError("Data outside figure axes.")
        return f"({left + width * (coverage - 30) / 50:.3f},{bottom + height * risk / 2.5:.3f})"

    lines = []
    right = left + width
    for j in range(6):
        risk = j / 2
        y = bottom + height * risk / 2.5
        lines.append(rf"\draw[optgrid] ({left},{y:.3f}) -- ({right},{y:.3f});")
        if show_y_labels:
            lines.append(rf"\node[anchor=east] at ({left - 3},{y:.3f}) {{{risk:g}}};")
    lines.append(rf"\draw[optaxis] ({left},{bottom + height}) -- ({left},{bottom - 2}) -- ({right},{bottom - 2});")
    for cov in range(30, 81, 10):
        x = left + width * (cov - 30) / 50
        lines.append(rf"\draw[optaxis] ({x:.3f},{bottom-2}) -- ++(0,-2.5);")
        lines.append(rf"\node[anchor=north] at ({x:.3f},{bottom-6}) {{{cov}}};")
    lines.append(rf"\node[font=\sffamily\bfseries\fontsize{{8}}{{9}}\selectfont] at ({left + width/2},{bottom + height + 8}) {{{title}}};")
    reference_cov = dict(rows)[0.15]["ternary"][0]
    reference_x = left + width * (reference_cov - 30) / 50
    lines.append(rf"\draw[black!40,line width=.4bp,dash pattern=on 1.2bp off 2bp] ({reference_x:.3f},{bottom}) -- ({reference_x:.3f},{bottom+height});")

    for name in ("ternary", "weakest", "residual"):
        # Delta=0 is the forced binary rule, drawn separately as the black square.
        if name == "ternary":
            points = [p[name] for w, p in rows if w > 0]
        else:
            points = sorted(set(p[name] for _, p in rows if name in p))
        coords = " ".join(xy(*point) for point in points)
        lines.append(rf"\draw[opt{name}] plot coordinates {{{coords}}};")
    # Distinguish coincident zero-risk segments in print as well as in colour.
    for w, p in rows:
        if w > 0 and round(w * 100) % 3 == 0 and "residual" in p:
            lines.append(r"\draw[optamber,fill=white,line width=.65bp] " + xy(*p["residual"]) + r" circle[radius=1.3bp];")
    lines.append(r"\fill[black!80] " + xy(*rows[0][1]["weakest"]) + r" ++(-1.7,-1.7) rectangle ++(3.4,3.4);")
    return lines


def draw(path):
    panels = read_panels(path)
    lines = [r"""\begin{tikzpicture}[x=1bp,y=1bp,line join=round,line cap=round,
every node/.style={font=\sffamily\fontsize{7.7}{8.5}\selectfont,inner sep=0pt,outer sep=0pt},
optgrid/.style={black!16,line width=.34bp},optaxis/.style={black!55,line width=.4bp},
optternary/.style={optteal,line width=1bp},
optweakest/.style={optpurple,line width=.9bp,dash pattern=on 4bp off 1.8bp},
optresidual/.style={optamber,line width=1.05bp,dash pattern=on .3bp off 2.0bp}]
\definecolor{optteal}{HTML}{125B62}
\definecolor{optpurple}{HTML}{714880}
\definecolor{optamber}{HTML}{A95608}
\path[use as bounding box] (0,0) rectangle (304,163);
\begin{pgfinterruptboundingbox}
\draw[optternary] (4,157) -- (15,157);
\node[anchor=west] at (18,157) {Ternary};
\draw[optweakest] (62,157) -- (73,157);
\node[anchor=west] at (76,157) {Binary: weakest probe};
\draw[optresidual] (157,157) -- (168,157);
\draw[optamber,fill=white,line width=.65bp] (162.5,157) circle[radius=1.3bp];
\node[anchor=west] at (171,157) {Binary: class residual};
\fill[black!80] (250,155.3) rectangle ++(3.4,3.4);
\node[anchor=west] at (257,157) {Full binary};
\node[rotate=90] at (5,80) {Errors among singletons (\%)};
\node at (165,4) {Coverage (\% of scanlines)};"""]
    lines.extend(panel(panels["forward"], 28, "Forward update", True))
    lines.extend(panel(panels["reverse"], 177, "Reverse update", False))
    lines.extend([r"\end{pgfinterruptboundingbox}", r"\end{tikzpicture}"])
    return "\n".join(lines) + "\n"


def compile_pdf(drawing, destination):
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        doc = (r"\documentclass[tikz,border=1bp]{standalone}" + "\n" +
               r"\begin{document}" + "\n" + drawing + r"\end{document}" + "\n")
        (folder / "risk_coverage.tex").write_text(doc, encoding="utf-8")
        subprocess.run(["xelatex", "-halt-on-error", "-interaction=nonstopmode",
                        "-no-shell-escape", "risk_coverage.tex"], cwd=folder, check=True)
        shutil.copyfile(folder / "risk_coverage.pdf", destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / "results" / "optical_matched.csv")
    parser.add_argument("--pdf", action="store_true")
    options = parser.parse_args()
    figure_dir = ROOT / "figures"
    figure_dir.mkdir(exist_ok=True)
    drawing = draw(options.input)
    (figure_dir / "risk_coverage.tex").write_text(drawing, encoding="utf-8")
    if options.pdf:
        compile_pdf(drawing, figure_dir / "risk_coverage.pdf")
