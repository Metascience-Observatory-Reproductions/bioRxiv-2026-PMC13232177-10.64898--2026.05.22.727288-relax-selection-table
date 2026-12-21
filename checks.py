"""Consistency checks on Table S2 that need no random-number generator.

Reads table_s2.csv (and figure_comparison.csv, written by make_overlays.py, if present).
"""
import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
T = list(csv.DictReader(open(HERE / "table_s2.csv", newline="")))
PART = {"rows 1-77 (mt, N-mt OXPHOS)": T[:77],
        "rows 78-110 (N-gly, N-cc, N-cr)": T[77:110],
        "rows 111-130 (N-rand)": T[110:]}
VALUE_COLUMNS = ["p-value", "k*", "w1_test", "w1_Ref", "w1_%", "w2_test", "w2_Ref", "w2_%",
                 "w3_test", "w3_Ref", "w3_%"]


def col(rows, c):
    return np.array([float(r[c]) for r in rows])


def main():
    n = 0

    def obs(text):
        nonlocal n
        n += 1
        print(f"{n}. {text}")

    # 1. p-values
    for name, rows in PART.items():
        p = col(rows, "p-value")
        obs(f"p-value, {name}: min {p.min():g}, max {p.max():g}; "
            f"{(p < 0.05).sum()} of {len(p)} below 0.05.")

    # 2. the three site-class proportions
    for name, rows in PART.items():
        s = col(rows, "w1_%") + col(rows, "w2_%") + col(rows, "w3_%")
        obs(f"w1_% + w2_% + w3_%, {name}: row sums from {s.min():.6f} to {s.max():.6f} "
            f"(mean {s.mean():.4f}).")

    # 3. w3_test below 1
    for name, rows in PART.items():
        w3 = col(rows, "w3_test")
        obs(f"w3_test, {name}: {(w3 < 1).sum()} of {len(w3)} below 1 "
            f"(range {w3.min():g} to {w3.max():g}).")

    # 4. Ref / test ratios, rows 1-77
    rows = PART["rows 1-77 (mt, N-mt OXPHOS)"]
    for w in ("w1", "w2", "w3"):
        ratio = col(rows, f"{w}_Ref") / col(rows, f"{w}_test")
        obs(f"{w}_Ref / {w}_test, rows 1-77: from {ratio.min():.5f} to {ratio.max():.5f}.")

    # 5. k*, rows 1-77
    k = col(rows, "k*")
    high = [(r["row"], r["Gene"], r["k*"]) for r in rows if float(r["k*"]) > 0.9]
    obs(f"k*, rows 1-77: {(k <= 0.9).sum()} of 77 between {k[k <= 0.9].min():g} and "
        f"{k[k <= 0.9].max():g}; the other {len(high)} are "
        + ", ".join(f"{g} {v}" for _, g, v in high) + ".")

    # 6. k*, rows 78-110: the cap
    rows2 = PART["rows 78-110 (N-gly, N-cc, N-cr)"]
    k2 = col(rows2, "k*")
    obs(f"k*, rows 78-110: max {k2.max():g}, printed exactly as 1.05 in "
        f"{sum(r['k*'] == '1.05' for r in rows2)} rows "
        f"({', '.join(r['Gene'] for r in rows2 if r['k*'] == '1.05')}); min {k2.min():g}.")

    # 7. the Results text's statistics, from the printed k* and p-values
    for group, text in (("mt", "82%"), ("N-mt OXPHOS", "88%")):
        g = [r for r in T if r["Gene Group"] == group]
        kk, pp = col(g, "k*"), col(g, "p-value")
        sig_low = ((kk < 1) & (pp < 0.05)).sum()
        obs(f"{group}: {sig_low} of {len(g)} genes have k* < 1 and p < 0.05 "
            f"({100 * sig_low / len(g):.1f}%; the Results say {text}); "
            f"k* ranges from {kk.min():g} to {kk.max():g}.")
    # printed minus generated for the 11 cells (replay.py, K_EDITED)
    offset = {"nad5": 0.7, "cox1": 0.4, "cox3": 0.3, "atp6": 1.0, "NDUS6": 1.0, "NDUA6": 1.0,
              "NDADB": 1.0, "NDUB9": 0.6, "SDH31": 1.0, "QCR71": 0.7, "COX11": 1.0}
    kgen = np.array([round(float(r["k*"]) - offset.get(r["Gene"], 0.0), 3) for r in T[:77]])
    pp = col(T[:77], "p-value")
    obs(f"With the 11 cells at their generated values, {((kgen < 1) & (pp < 0.05)).sum()} of 77 "
        f"mt and N-mt OXPHOS genes would have k* < 1 and p < 0.05; k* would range from "
        f"{kgen.min():g} to {kgen.max():g} (N-mt OXPHOS: {kgen[17:].min():g} to "
        f"{kgen[17:].max():g}).")

    # 8. printing format
    for name, rows in PART.items():
        cells = [r[c] for r in rows for c in VALUE_COLUMNS]
        trailing0 = sum(1 for c in cells if "." in c and c.endswith("0"))
        obs(f"Printing, {name}: {trailing0} of {len(cells)} cells end in a trailing zero.")

    # 9. Figure 4
    fc = HERE / "figure_comparison.csv"
    if fc.exists():
        rows_fc = list(csv.DictReader(open(fc, newline="")))
        tot = sum(int(r["table_values"]) for r in rows_fc)
        hit = sum(int(r["reproduced_with_dot"]) + int(r["other_with_dot"]) for r in rows_fc)
        obs(f"Figure 4: {hit} of {tot} Table S2 k* values have a dot of the stated P-value "
            f"colour at their height ({rows_fc[0]['tolerance']}). Per group, with the control "
            "(the same values moved by 3% up and down): "
            + "; ".join(f"{r['group']} {int(r['reproduced_with_dot']) + int(r['other_with_dot'])}"
                        f"/{r['table_values']}, control {r['control_k_x_1.03_or_div_1.03_with_dot']}"
                        for r in rows_fc) + ".")


if __name__ == "__main__":
    main()
