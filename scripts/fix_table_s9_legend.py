#!/usr/bin/env python3
"""Table S9 sheet: header spelling, legend text and the coloured squares of the colour key.
The key colours are the fill colours of the data cells of each functional category. Run in place; idempotent."""
import sys
from pathlib import Path
import openpyxl
from openpyxl.cell.rich_text import CellRichText, TextBlock
from openpyxl.cell.text import InlineFont
from openpyxl.styles import Alignment

path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "Supplementary_Tables_S1_to_S15.xlsx"
wb = openpyxl.load_workbook(path, rich_text=True)
ws = wb["Table S9"]
for c in ws[3]:
    if c.value == "Metallophoe":
        c.value = "Metallophore"
KEY = ["FFFF0000", "FF00B0F0", "FF00B050", "FFED7D31", "FFFFCCFF", "FFD0CECE"]   # order of the six legend lines
ADD = ("NRPS regions whose predicted products are metal-chelating were also counted as metallophore "
       "rather than NRPS. ")
ANCHOR = "NRP-metallophore and CDPS-associated metallophore clusters. "
cell = ws["A218"]
text = str(cell.value).replace("Table S6 |", "Table S9 |")
if ADD not in text:
    assert ANCHOR in text
    text = text.replace(ANCHOR, ANCHOR + ADD)
base = InlineFont(rFont="Calibri", sz=11)
parts = text.split("\u23f9")
assert len(parts) == len(KEY) + 1, len(parts)
rich = CellRichText(TextBlock(base, parts[0]))
for colour, rest in zip(KEY, parts[1:]):
    rich.append(TextBlock(InlineFont(rFont="Calibri", sz=11, b=True, color=colour), "\u25a0"))
    rich.append(TextBlock(base, rest))
cell.value = rich
cell.alignment = Alignment(wrap_text=True, vertical="top")
wb.save(path)
print("Table S9 legend and header updated:", path)
