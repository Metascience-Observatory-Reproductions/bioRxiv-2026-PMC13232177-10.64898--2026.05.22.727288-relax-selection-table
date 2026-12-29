"""Compare Figure 4 (k per gene) with the k* column of Table S2.

Figure 4 is a raster image inside the article PDF (page 42). This script
  1. extracts that image from sources/10.64898--2026.05.22.727288.pdf;
  2. finds the plotted dots by colour (dark blue: P < 0.05; orange: P >= 0.05);
  3. places every Table S2 k* value on the figure's own y axis (calibrated from two labelled
     gridlines, log scale) and checks for a dot of the expected colour at that height within
     the gene group's column;
  4. writes figure_points.csv (the measured dot centres), figure_comparison.csv (counts) and
     overlays/figure_4_replot.png (table values and measured dots, no published pixels: the
     article is CC BY-NC-ND), plus a local overlay on the published image under
     sources/overlays_local/ that is not committed.
Reads compare.csv (run replay.py first).
"""
import csv
from pathlib import Path

import fitz  # PyMuPDF
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import fetch_sources

fetch_sources.fetch()   # downloads what this script reads into sources/, if it is not there

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.64898--2026.05.22.727288.pdf"
PAGE = 41                 # 0-based index of PDF page 42, which holds Figure 4

# --- axis calibration, from the figure's own gridlines (pixels of the extracted 963 x 569 image)
# The labelled gridlines "2.0" and "0.4" are 2-pixel grey lines; these are their centres,
# weighted by darkness, measured at x = 110. The y axis is logarithmic.
Y_PIX_2_0 = 61.7
Y_PIX_0_4 = 512.4
# The six group columns are centred on the vertical gridlines (measured at y = 525).
GROUP_X = {"mt": 148, "N-mt OXPHOS": 291, "N-gly": 434, "N-cc": 577.5, "N-cr": 720.5,
           "N-rand": 863.5}
GROUP_HALF_WIDTH = 60
# The figure's legend ("P value", two sample dots) occupies this box; its dots are not data.
LEGEND_BOX = (750, 60, 880, 170)          # x0, y0, x1, y1 in pixels
DOT_TOL_PIX = 1.5         # a value is "plotted" if a dot centre lies within this many pixels


def k_to_y(k):
    return Y_PIX_2_0 + (Y_PIX_0_4 - Y_PIX_2_0) * np.log(2.0 / np.asarray(k)) / np.log(5.0)


def y_to_k(y):
    return 2.0 / np.exp((np.asarray(y) - Y_PIX_2_0) / (Y_PIX_0_4 - Y_PIX_2_0) * np.log(5.0))


def figure_image():
    doc = fitz.open(PDF)
    page = doc[PAGE]
    best = max(page.get_images(full=True), key=lambda im: im[2] * im[3])   # the 963 x 569 plot
    pix = fitz.Pixmap(doc, best[0])
    arr = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
    return arr[..., :3].astype(int)


def colour_masks(img):
    r, g, b = img[..., 0], img[..., 1], img[..., 2]
    blue = (b - r > 30) & (g < 120) & (r < 140)              # dark blue dots (also under purple)
    orange = (r > 180) & (g < 200) & (b < 140) & (r - b > 50)  # orange dots (also under purple)
    return {"P < 0.05": blue, "P >= 0.05": orange}


def dot_centres(mask):
    """Pixels where a disk of radius 2 fits inside the mask (dots are 7 px across)."""
    h, w = mask.shape
    ok = mask.copy()
    for dy in range(-2, 3):
        for dx in range(-2, 3):
            if dx * dx + dy * dy <= 4:
                shifted = np.zeros_like(mask)
                ys = slice(max(0, -dy), h - max(0, dy))
                yd = slice(max(0, dy), h - max(0, -dy))
                xs = slice(max(0, -dx), w - max(0, dx))
                xd = slice(max(0, dx), w - max(0, -dx))
                shifted[yd, xd] = mask[ys, xs]
                ok &= shifted
    return ok


def components(mask):
    """Connected components (4-neighbour) of a boolean mask; returns list of pixel arrays."""
    seen = np.zeros_like(mask)
    out = []
    for y0, x0 in zip(*np.nonzero(mask)):
        if seen[y0, x0]:
            continue
        stack, pts = [(y0, x0)], []
        seen[y0, x0] = True
        while stack:
            y, x = stack.pop()
            pts.append((y, x))
            for ny, nx in ((y + 1, x), (y - 1, x), (y, x + 1), (y, x - 1)):
                if 0 <= ny < mask.shape[0] and 0 <= nx < mask.shape[1] and mask[ny, nx] \
                        and not seen[ny, nx]:
                    seen[ny, nx] = True
                    stack.append((ny, nx))
        out.append(np.array(pts))
    return out


def main():
    img = figure_image()
    rows = list(csv.DictReader(open(HERE / "compare.csv", newline="")))
    masks = colour_masks(img)
    centres = {name: dot_centres(m) for name, m in masks.items()}

    # measured dots: one centre per connected cluster of centre pixels
    points = []
    for name, cmask in centres.items():
        for comp in components(cmask):
            cy, cx = comp[:, 0].mean(), comp[:, 1].mean()
            group = min(GROUP_X, key=lambda gname: abs(GROUP_X[gname] - cx))
            if abs(GROUP_X[group] - cx) > GROUP_HALF_WIDTH or not (40 < cy < 534):
                continue
            x0, y0, x1, y1 = LEGEND_BOX
            if x0 <= cx <= x1 and y0 <= cy <= y1:
                continue
            points.append({"group": group, "colour": name, "x_pix": round(cx, 1),
                           "y_pix": round(cy, 1), "k_read": round(float(y_to_k(cy)), 4)})
    with open(HERE / "figure_points.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(points[0]))
        wr.writeheader()
        wr.writerows(sorted(points, key=lambda p: (list(GROUP_X).index(p["group"]), p["y_pix"])))

    # table values against the figure
    values = []
    for r in rows:
        k = float(r["k*_published"])
        p = float(r["p-value_published"])
        colour = "P < 0.05" if p < 0.05 else "P >= 0.05"
        reproduced = r["k*_generated"] != "" and r["k*_diff"] != "" and \
            round(float(r["k*_generated"]), 3 if int(r["row"]) <= 77 else 8) == k
        y = float(k_to_y(k))
        x0 = GROUP_X[r["Gene Group"]]
        band = centres[colour][:, int(x0 - GROUP_HALF_WIDTH):int(x0 + GROUP_HALF_WIDTH) + 1]
        lo, hi = int(np.ceil(y - DOT_TOL_PIX)), int(np.floor(y + DOT_TOL_PIX))
        found = bool(band[lo:hi + 1].any())
        # negative control: the same value moved up and down by 3% must not find a dot as often
        shifted_found = 0
        for factor in (1.03, 1 / 1.03):
            ys = float(k_to_y(k * factor))
            slo, shi = int(np.ceil(ys - DOT_TOL_PIX)), int(np.floor(ys + DOT_TOL_PIX))
            shifted_found += bool(band[slo:shi + 1].any())
        values.append({"row": int(r["row"]), "group": r["Gene Group"], "gene": r["Gene"], "k": k,
                       "y": y, "colour": colour, "reproduced": reproduced, "found": found,
                       "shifted_found": shifted_found})

    # dots with no table value of their colour within the tolerance in their column
    unmatched = 0
    for pt in points:
        ys = [v["y"] for v in values if v["group"] == pt["group"] and v["colour"] == pt["colour"]]
        if not ys or min(abs(pt["y_pix"] - y) for y in ys) > DOT_TOL_PIX + 1:
            unmatched += 1
            pt["unmatched"] = True

    tol_k = float(y_to_k(k_to_y(1.0) - DOT_TOL_PIX) - 1.0)
    comp_rows = []
    for gname in GROUP_X:
        vs = [v for v in values if v["group"] == gname]
        rep = [v for v in vs if v["reproduced"]]
        oth = [v for v in vs if not v["reproduced"]]
        pts = [p for p in points if p["group"] == gname]
        comp_rows.append({
            "panel": "Fig. 4", "group": gname, "table_values": len(vs),
            "reproduced_values": len(rep), "reproduced_with_dot": sum(v["found"] for v in rep),
            "other_values": len(oth), "other_with_dot": sum(v["found"] for v in oth),
            "measured_dot_clusters": len(pts),
            "clusters_without_table_value": sum(1 for p in pts if p.get("unmatched")),
            "control_k_x_1.03_or_div_1.03_with_dot": f"{sum(v['shifted_found'] for v in vs)} of {2 * len(vs)}",
            "tolerance": f"+-{DOT_TOL_PIX} px (about +-{100 * tol_k:.1f}% of k)"})
    with open(HERE / "figure_comparison.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(comp_rows[0]))
        wr.writeheader()
        wr.writerows(comp_rows)

    n_found = sum(v["found"] for v in values)
    title = (f"Fig. 4: {n_found} of {len(values)} Table S2 k* values have a dot of the "
             f"stated colour at their height (+-{DOT_TOL_PIX} px)")

    # ---- committed replot: table values and measured dots, no published pixels
    out = HERE / "overlays"
    out.mkdir(exist_ok=True)
    fig, ax = plt.subplots(figsize=(10, 6), dpi=110)
    for i, gname in enumerate(GROUP_X):
        for v in values:
            if v["group"] != gname:
                continue
            ax.hlines(v["k"], i - 0.32, i + 0.32, colors="red" if v["reproduced"] else "blue",
                      lw=0.8, alpha=0.8)
        for p in points:
            if p["group"] != gname:
                continue
            ax.plot(i + (p["x_pix"] - GROUP_X[gname]) / 143.0, p["k_read"], "o", ms=4,
                    mfc="none", mec="#1f3a66" if p["colour"] == "P < 0.05" else "#e08a00", mew=1)
    ax.set_yscale("log")
    ax.set_ylim(float(y_to_k(534)), float(y_to_k(40)))
    ax.set_yticks([0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0])
    ax.set_yticklabels(["0.4", "0.6", "0.8", "1.0", "1.2", "1.4", "1.6", "1.8", "2.0"])
    ax.minorticks_off()
    ax.axhline(1.0, color="k", ls="--", lw=0.8)
    ax.set_xticks(range(6))
    ax.set_xticklabels(["mt", "N-mt OXPHOS", "Glycolysis", "Cell Cycle", "Cytosolic\nribosomal",
                        "Random nuclear\nproteins"])
    ax.set_xlim(-0.5, 5.5)
    ax.set_ylabel("k")
    from matplotlib.lines import Line2D
    ax.legend(handles=[
        Line2D([], [], color="red", lw=1, label="Table S2 k*, reproduced by the generator"),
        Line2D([], [], color="blue", lw=1, label="Table S2 k*, not reproduced"),
        Line2D([], [], ls="", marker="o", mfc="none", mec="#1f3a66",
               label="dot measured in Fig. 4, P < 0.05 colour"),
        Line2D([], [], ls="", marker="o", mfc="none", mec="#e08a00",
               label="dot measured in Fig. 4, P >= 0.05 colour")],
        loc="upper right", fontsize=8)
    ax.set_title(title + "\nreplotted from Table S2 and the dot positions measured in Fig. 4",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "figure_4_replot.png")
    plt.close(fig)

    # ---- local overlay on the published image (not committed: CC BY-NC-ND)
    local = HERE / "sources" / "overlays_local"
    local.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(19, 5.8), dpi=110)
    for a in axes:
        a.imshow(img.astype(np.uint8))
        a.axis("off")
    axes[0].set_title("Fig. 4 as published")
    for v in values:
        x0 = GROUP_X[v["group"]]
        axes[1].hlines(v["y"], x0 - 45, x0 + 45, colors="red" if v["reproduced"] else "blue",
                       lw=0.6)
    for kk in (0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0):   # calibration check marks
        axes[1].hlines(float(k_to_y(kk)), 52, 64, colors="lime", lw=1.2)
    axes[1].set_title(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(local / "figure_4_overlay.png")
    plt.close(fig)

    for c in comp_rows:
        print(c)
    print(f"{len(points)} dot clusters measured; {unmatched} without a table value nearby")
    print(title)


if __name__ == "__main__":
    main()
