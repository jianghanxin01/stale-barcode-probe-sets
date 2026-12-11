"""Optional cross-check against bars drawn by the separate ReportLab implementation."""
import reportlab
from reportlab.graphics.barcode.eanbc import Ean13BarcodeWidget
from experiment import pairs, read_rows, ROOT
from audit import ean13

codes = {code for _,a,b in pairs() for code in (a,b)}
for panel_file in ("catalog_expanded.csv", "princeton_paperbacks.csv"):
    codes.update(row["isbn"] for row in read_rows(panel_file))
for code in sorted(codes):
    widget = Ean13BarcodeWidget(code[:12], barWidth=1, quiet=False, humanReadable=False)
    modules = ["0"]*95
    for rect in widget.draw().contents:
        if rect.fillColor is not None:
            left, width = round(rect.x), round(rect.width)
            modules[left:left+width] = ["1"]*width
    assert "".join(modules) == ean13(code), code
message = f"{len(codes)} distinct encodings agree with ReportLab {reportlab.Version}."
(ROOT/"results"/"encoder_check.txt").write_text(message+"\n")
print(message)
