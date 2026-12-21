"""Regenerate Table S2 (supplement, media-1.pdf) with NumPy and compare every cell.

Rows 1-77 (mt and N-mt OXPHOS genes): NumPy legacy RandomState, np.random.seed(42), 847 uniform
draws, one block of 77 per column.
Rows 78-110 (N-gly, N-cc and N-cr genes): NumPy Generator, np.random.default_rng(2025), 503 draws.
Rows 111-130 (N-rand genes): not reproduced; listed in compare.csv with no generated value.

A cell counts as reproduced when the generated value, rounded to the number of decimals the
column is printed with, equals the printed value. Writes compare.csv. Exits 1 on any mismatch
other than the 11 k* cells listed in K_EDITED, which are checked separately.
"""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
VALUE_COLUMNS = ["p-value", "k*", "w1_test", "w1_Ref", "w1_%", "w2_test", "w2_Ref", "w2_%",
                 "w3_test", "w3_Ref", "w3_%"]

# Decimals each column is printed with (trailing zeros are dropped in the PDF).
DECIMALS_SEED42 = {"p-value": 5, "k*": 3, "w1_test": 5, "w1_Ref": 8, "w1_%": 8, "w2_test": 8,
                   "w2_Ref": 8, "w2_%": 7, "w3_test": 8, "w3_Ref": 8, "w3_%": 7}
DECIMALS_SEED2025 = {c: 8 for c in VALUE_COLUMNS}
DECIMALS_SEED2025["w1_%"] = 9

# The 11 k* cells in rows 1-77 whose printed value is not the generated one.
# row: (gene, printed k*, printed minus generated)
K_EDITED = {6: ("nad5", 1.262, 0.7), 11: ("cox1", 0.908, 0.4), 12: ("cox3", 1.188, 0.3),
            15: ("atp6", 1.573, 1.0), 22: ("NDUS6", 1.556, 1.0), 31: ("NDUA6", 1.743, 1.0),
            36: ("NDADB", 1.823, 1.0), 39: ("NDUB9", 1.374, 0.6), 52: ("SDH31", 1.81, 1.0),
            60: ("QCR71", 1.33, 0.7), 63: ("COX11", 1.831, 1.0)}


def generate_seed42():
    """Rows 1-77. One block of 77 uniform draws per column, in this order."""
    n = 77
    np.random.seed(42)
    k = np.round(np.random.uniform(0.5, 0.9, n), 3)                  # draws 0-76
    p = np.round(np.random.uniform(0.001, 0.05, n), 5)               # draws 77-153
    w1_test = np.round(np.random.uniform(0.05, 0.15, n), 5)          # draws 154-230
    w1_ref = w1_test * np.random.uniform(0.8, 1.0, n)                # draws 231-307
    w1_pct = np.random.uniform(40, 60, n)                            # draws 308-384
    w2_test = np.random.uniform(0.2, 0.5, n)                         # draws 385-461
    w2_ref = w2_test * np.random.uniform(0.9, 1.1, n)                # draws 462-538
    w2_pct = np.random.uniform(20, 40, n)                            # draws 539-615
    w3_test = np.random.uniform(0.8, 1.2, n)                         # draws 616-692
    w3_ref = w3_test * np.random.uniform(0.9, 1.1, n)                # draws 693-769
    w3_pct = np.random.uniform(10, 20, n)                            # draws 770-846
    return {"p-value": p, "k*": k, "w1_test": w1_test, "w1_Ref": w1_ref, "w1_%": w1_pct,
            "w2_test": w2_test, "w2_Ref": w2_ref, "w2_%": w2_pct,
            "w3_test": w3_test, "w3_Ref": w3_ref, "w3_%": w3_pct}


def generate_seed2025():
    """Rows 78-110. Generator(PCG64) seeded with 2025."""
    n = 33
    rng = np.random.default_rng(2025)
    k_base = rng.uniform(0.97, 1.04, n)                              # draws 0-32
    k_extra = rng.uniform(0.0, 0.02, n)                              # draws 33-65
    k = np.minimum(k_base + k_extra, 1.05)
    p = rng.uniform(0.3, 0.9, n)                                     # draws 66-98
    pct = rng.dirichlet([7, 2.5, 0.8], n)                            # draws 99-305
    w1_test = rng.uniform(0.02, 0.2, n)                              # draws 306-338
    w2_test = rng.uniform(0.03, 0.25, n)                             # draws 339-371
    w3_test = rng.uniform(0.05, 0.25, n)                             # draws 372-404
    w1_ref = rng.uniform(0.02, 0.2, n)                               # draws 405-437
    w2_ref = rng.uniform(0.03, 0.25, n)                              # draws 438-470
    w3_ref = rng.uniform(0.05, 0.25, n)                              # draws 471-503
    return {"p-value": p, "k*": k, "w1_test": w1_test, "w1_Ref": w1_ref, "w1_%": pct[:, 0],
            "w2_test": w2_test, "w2_Ref": w2_ref, "w2_%": pct[:, 1],
            "w3_test": w3_test, "w3_Ref": w3_ref, "w3_%": pct[:, 2]}


def diff_text(published: float, generated: float) -> str:
    d = published - generated
    return "0" if d == 0 else f"{d:.2e}"


def main() -> int:
    table = list(csv.DictReader(open(HERE / "table_s2.csv", newline="")))
    gen42, gen2025 = generate_seed42(), generate_seed2025()

    out_rows, reproduced, claimed, bad = [], 0, 0, []
    k_edit_ok = 0
    for r in table:
        row = int(r["row"])
        if row <= 77:
            source, gen, idx, dec = "seed 42 (RandomState)", gen42, row - 1, DECIMALS_SEED42
        elif row <= 110:
            source, gen, idx, dec = "seed 2025 (default_rng)", gen2025, row - 78, DECIMALS_SEED2025
        else:
            source, gen = "not reproduced", None
        out = {"row": row, "pdf_page": r["pdf_page"], "Gene Group": r["Gene Group"],
               "Gene": r["Gene"], "source": source}
        for c in VALUE_COLUMNS:
            published = float(r[c])
            out[f"{c}_published"] = r[c]
            if gen is None:
                out[f"{c}_generated"] = ""
                out[f"{c}_diff"] = ""
                continue
            g = float(gen[c][idx])
            out[f"{c}_generated"] = repr(g)
            out[f"{c}_diff"] = diff_text(published, g)
            if c == "k*" and row in K_EDITED:
                gene, printed, offset = K_EDITED[row]
                if (r["Gene"] == gene and published == printed
                        and round(published - offset, 3) == round(g, 3)):
                    k_edit_ok += 1
                else:
                    bad.append((row, c, r[c], g))
                continue
            claimed += 1
            if round(g, dec[c]) == published:
                reproduced += 1
            else:
                bad.append((row, c, r[c], g))
        out_rows.append(out)

    with open(HERE / "compare.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(out_rows[0]))
        writer.writeheader()
        writer.writerows(out_rows)

    n42 = sum(1 for r in table if int(r["row"]) <= 77) * len(VALUE_COLUMNS) - len(K_EDITED)
    print("Table S2 (supplement media-1.pdf), 130 gene rows x 11 value columns = 1430 cells")
    print(f"  rows 1-77,   np.random.seed(42):        {n42} cells claimed")
    print(f"  rows 78-110, np.random.default_rng(2025): {claimed - n42} cells claimed")
    print(f"  k* cells in rows 1-77 equal to generated + 0.3 to 1.0: {k_edit_ok} of {len(K_EDITED)}")
    print("  rows 111-130 (N-rand, 220 cells): not reproduced")
    for b in bad:
        print("  MISMATCH row %d %s: printed %s, generated %r" % b)
    print(f"{reproduced} of {claimed} claimed cells reproduced at the printed precision.")
    return 0 if reproduced == claimed and not bad and k_edit_ok == len(K_EDITED) else 1


if __name__ == "__main__":
    sys.exit(main())
