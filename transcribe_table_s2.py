"""Transcribe Table S2 from the supplementary PDF (media-1.pdf, pages 5-11) into table_s2.csv.

Reads sources/media-1.pdf (download it from the article's Supplement 1 link; see README).
Each cell's text is kept exactly as printed: a number that wraps onto a second line inside its
cell is joined back together ("0.13379" + "136" -> "0.13379136").
"""
import csv
import sys
from pathlib import Path

import fitz  # PyMuPDF

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "media-1.pdf"
COLUMNS = ["Gene Group", "Gene", "p-value", "k*", "w1_test", "w1_Ref", "w1_%",
           "w2_test", "w2_Ref", "w2_%", "w3_test", "w3_Ref", "w3_%"]


def main() -> int:
    doc = fitz.open(PDF)
    rows = []
    for page_index in range(4, 11):              # PDF pages 5-11
        table = doc[page_index].find_tables().tables[0]
        for cells in table.extract():
            cells = [(c or "").replace("\n", "").strip() for c in cells]
            if cells[0].startswith("Gene"):      # the header row on page 5
                continue
            cells[0] = cells[0].replace("N-mtOXPHOS", "N-mt OXPHOS")
            rows.append([len(rows) + 1, page_index + 1] + cells)
    with open(HERE / "table_s2.csv", "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["row", "pdf_page"] + COLUMNS)
        writer.writerows(rows)
    print(f"{len(rows)} rows written to table_s2.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
