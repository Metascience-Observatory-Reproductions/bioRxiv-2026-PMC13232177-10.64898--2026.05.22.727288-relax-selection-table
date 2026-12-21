"""Print the two README tables from compare.csv: published vs generated, and blocks by seed."""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROWS = list(csv.DictReader(open(HERE / "compare.csv", newline="")))
SHOW = ["p-value", "k*", "w1_test", "w1_Ref", "w1_%"]
DEC42 = {"p-value": 5, "k*": 3, "w1_test": 5, "w1_Ref": 8, "w1_%": 8}
DEC2025 = {"p-value": 8, "k*": 8, "w1_test": 8, "w1_Ref": 8, "w1_%": 9}
PICK = [1, 2, 3, 6, 76, 77, 78, 79, 80, 82, 109, 110]   # first/last rows of each block, plus nad5, TPIS


def shown(r, c):
    g = r[f"{c}_generated"]
    if g == "":
        return ""
    dec = DEC42 if int(r["row"]) <= 77 else DEC2025
    return f"{round(float(g), dec[c]):.{dec[c]}f}".rstrip("0").rstrip(".")


def published_vs_generated():
    out = ["<table>", "<tr><th rowspan=2>row</th><th rowspan=2>Gene Group</th>"
           "<th rowspan=2>Gene</th>"
           + "".join(f"<th colspan=2>{c}</th>" for c in SHOW) + "</tr>",
           "<tr>" + "<th>published</th><th>generated</th>" * len(SHOW) + "</tr>"]
    for r in ROWS:
        if int(r["row"]) not in PICK:
            continue
        cells = "".join(f"<td>{r[c + '_published']}</td><td>{shown(r, c)}</td>" for c in SHOW)
        out.append(f"<tr><td>{r['row']}</td><td>{r['Gene Group']}</td><td>{r['Gene']}</td>"
                   f"{cells}</tr>")
    out.append("</table>")
    return "\n".join(out)


def blocks_by_seed():
    # one block per column per seed, from replay.py's draw order
    spec = [("42", "NumPy legacy `RandomState` (`np.random.seed`)", 11, "0-846",
             "rows 1-77 (mt, N-mt OXPHOS; PDF pages 5-9), all 11 value columns"),
            ("2025", "NumPy `Generator` PCG64 (`np.random.default_rng`)", 10, "0-503",
             "rows 78-110 (N-gly, N-cc, N-cr; PDF pages 9-10), all 11 value columns")]
    lines = ["| seed | generator | blocks | cells reproduced | draws used | where |",
             "|---|---|---|---|---|---|"]
    total_cells = 0
    for seed, gen, blocks, draws, where in spec:
        sel = [r for r in ROWS if r["source"].startswith(f"seed {seed} ")]
        n = 0
        for r in sel:
            for c in ["p-value", "k*", "w1_test", "w1_Ref", "w1_%", "w2_test", "w2_Ref", "w2_%",
                      "w3_test", "w3_Ref", "w3_%"]:
                edited_k = c == "k*" and int(r["row"]) <= 77 and r[f"{c}_diff"] != "0"
                if r[f"{c}_generated"] != "" and not edited_k:
                    n += 1
        total_cells += n
        lines.append(f"| {seed} | {gen} | {blocks} | {n} | {draws} | {where} |")
    lines.append(f"| **total** | | **21** | **{total_cells}** | | |")
    return "\n".join(lines)


if __name__ == "__main__":
    print(published_vs_generated())
    print()
    print(blocks_by_seed())
