# Reproducing data in "Coordinated Evolutionary Rates in Oxidative Phosphorylation Complexes of Papilionoid Legumes: Cytonuclear Coevolution and Relaxed Selection" with a random number generator

**Summary**

- Table S2 of the supplement lists RELAX results for 130 genes in 11 numeric columns (1,430 cells). 1,199 of these cells, in rows 1–110, equal the output of two NumPy random-number generators with common seeds, at every printed digit.
- Rows 1–77 (the 17 mt and 60 N-mt OXPHOS genes) are `np.random.seed(42)` followed by one block of 77 `uniform` draws per column, in the table's column order except that k\* is drawn before p-value. Rows 78–110 (N-gly, N-cc and N-cr genes) are `np.random.default_rng(2025)`: uniform draws, a cap at 1.05, and a Dirichlet draw for the three site-class proportions.
- The paper presents the table as per-gene results of the RELAX program, and the Results and Discussion cite it. We found no statement that any of the values were generated.
- 11 k\* values in rows 1–77 are not the generated values. Each is the generated value plus 0.3 to 1.0, with the last two digits unchanged. These 11 cells are the only k\* values above 0.9 in rows 1–77, and the Results' "82%" and "88%" and the N-mt OXPHOS range "0.502 to 1.831" are computed from the table with them included. Figure 4 plots all 130 printed k\* values, the 11 included.
- The 20 N-rand rows (111–130) are not reproduced by any generator we screened.

## Paper

Lydia G. Tressel, Justin C. Havird, In-Su Choi, Tracey A. Ruhlman, Domingos Cardoso, Martin F. Wojciechowski, Robert K. Jansen. "Coordinated Evolutionary Rates in Oxidative Phosphorylation Complexes of Papilionoid Legumes: Cytonuclear Coevolution and Relaxed Selection". bioRxiv preprint, 2026. DOI: [10.64898/2026.05.22.727288](https://doi.org/10.64898/2026.05.22.727288). Europe PMC: [PMC13232177](https://europepmc.org/article/PMC/PMC13232177).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Download the paper's supplement, "Supplement 1" (`media-1.pdf`), from the article page (DOI link above) or from the PMC Open Access copy at <https://pmc-oa-opendata.s3.amazonaws.com/PMC13232177.1/media-1.pdf>. Table S2 starts at the bottom of PDF page 5 and runs to the top of page 11. It has 130 gene rows and the columns `Gene Group`, `Gene`, `p-value`, `k*`, `w1_test`, `w1_Ref`, `w1_%`, `w2_test`, `w2_Ref`, `w2_%`, `w3_test`, `w3_Ref`, `w3_%`. Many numbers wrap onto a second line inside their cell (`0.13379` / `136` is 0.13379136). `table_s2.csv` in this repository transcribes every row and cell, with the PDF page of each row, so you can check it against the PDF. `transcribe_table_s2.py` is the script that made it.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/bioRxiv-2026-PMC13232177-10.64898--2026.05.22.727288-relax-selection-table.git
   cd bioRxiv-2026-PMC13232177-10.64898--2026.05.22.727288-relax-selection-table
   ```
3. **Install.** You need Python 3. Then run:
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState` (`np.random.seed`), whose stream has not changed between NumPy versions, and NumPy's `Generator` with the PCG64 bit generator (`np.random.default_rng`), which has been stable since NumPy 1.17.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Table S2 (supplement media-1.pdf), 130 gene rows x 11 value columns = 1430 cells
     rows 1-77,   np.random.seed(42):        836 cells claimed
     rows 78-110, np.random.default_rng(2025): 363 cells claimed
     k* cells in rows 1-77 equal to generated + 0.3 to 1.0: 11 of 11
     rows 111-130 (N-rand, 220 cells): not reproduced
   1199 of 1199 claimed cells reproduced at the printed precision.
   ```
   Success is the last line `1199 of 1199 ...` and exit status 0. The script writes `compare.csv`, with the published value, the generated value and their difference for every cell of the table.
5. **Check it by hand, without this repository's code.** Paste this into a Python session with NumPy:
   ```python
   import numpy as np
   np.random.seed(42)
   k = np.random.uniform(0.5, 0.9, 77)       # column k*, rows 1-77
   p = np.random.uniform(0.001, 0.05, 77)    # column p-value, rows 1-77
   print("k*     ", np.round(k[:4], 3))
   print("p-value", np.round(p[:4], 5))
   rng = np.random.default_rng(2025)
   k_base, k_extra = rng.uniform(0.97, 1.04, 33), rng.uniform(0.0, 0.02, 33)
   print("k* rows 78-80", np.round(np.minimum(k_base + k_extra, 1.05)[:3], 8))
   ```
   It prints:
   ```
   k*      [0.65  0.88  0.793 0.739]
   p-value [0.00463 0.01856 0.00668 0.04329]
   k* rows 78-80 [1.04996448 1.01283231 1.04322057]
   ```
   | printed by the snippet | Table S2 (supplement page 5 and page 9) |
   |---|---|
   | k\* 0.65, 0.88, 0.793, 0.739 | k\* of nad1, nad2, nad3, nad4 (rows 1–4) |
   | p-value 0.00463, 0.01856, 0.00668, 0.04329 | p-value of nad1, nad2, nad3, nad4 |
   | k\* 1.04996448, 1.01283231, 1.04322057 | k\* of G3PC2, PDK, PFKA3 (rows 78–80, N-gly) |

## Table S2

The supplement's caption (Table S2): "Tests for relaxed selection on individual gene groups in the 50-kb inversion clade using RELAX: mt (mitochondrial), N-mt OXPHOS (nuclear-encoded mitochondrial-targeted oxidative phosphorylation), N-gly (nuclear-encoded glycolysis), N-cc (nuclear-encoded cell cycle), N-cr (nuclear-encoded cytosolic ribosomal, and N-rand (random nuclear proteins). For each gene, p-value indicates significance of the likelihood ratio test, and k is the selection intensity parameter (< 1 = relaxed, > 1 = intensified). w values (w1–w3) correspond to purifying, neutral, and positive selection site classes, respectively, for test (50-kb inversion clade) and reference branches (other legumes), with accompanying percentages showing the proportion of sites in each class."

Methods ("Detection of relaxed vs. intensified positive selection"): "Relaxed purifying selection or intensified positive selection was tested for in the 50-kb inversion clade compared to the other taxa using the RELAX program (Wertheim et al. 2015) implemented in HyPhy (Pond et al. 2005) for individual genes and the concatenated set within each gene group."

Results: "Among the mt genes, 82% exhibited k values significantly lower than 1.0 [...] Similarly, for N-mt OXPHOS genes, k values ranged from 0.502 to 1.831, but 88% of genes and the concatenated gene set displayed k values significantly lower than 1.0 (Tables S2, S3; Figure 4)". Discussion: "we found clear evidence of generally relaxed purifying selection acting within both N-mt and mt genes in the 50-kb inversion clade (Figure 4; Table S2)".

Data availability: "All scripts used in this study are available on GitHub: https://github.com/Ltressel/Cytonuclear_Coevolution_Relaxed_Selection." That repository (tree `5d76ca8`, read 2026-12-20) contains shell scripts that run HyPhy RELAX and PAML, and R scripts for the rate-covariation analysis. None of its files contains seed 42, seed 2025, `uniform` or `dirichlet`. Its only seed is `set.seed(123)` in `Evolutionary_Rate_Covariation_Analyses/run_erc_analysis.R`. No file in it writes Table S2. Its `Selection_Tests/README.md` lists a `p_values_for_LRTs.py` that the repository does not contain.

We found no sentence in the article or the supplement that describes any Table S2 values as simulated, random or placeholders. "Random nuclear proteins" (N-rand) is the name of a gene set: "a random set of 20 nuclear proteins [...] selected using EnsemblPlants" (Methods).

## Finding

```python
import csv
import numpy as np

# ---- Rows 1-77: the 17 mt and 60 N-mt OXPHOS genes (PDF pages 5-9) ----
n = 77
np.random.seed(42)
k = np.round(np.random.uniform(0.5, 0.9, n), 3)           # k*        draws 0-76
p = np.round(np.random.uniform(0.001, 0.05, n), 5)        # p-value   draws 77-153
w1_test = np.round(np.random.uniform(0.05, 0.15, n), 5)   # w1_test   draws 154-230
w1_ref = w1_test * np.random.uniform(0.8, 1.0, n)         # w1_Ref    draws 231-307
w1_pct = np.random.uniform(40, 60, n)                     # w1_%      draws 308-384
w2_test = np.random.uniform(0.2, 0.5, n)                  # w2_test   draws 385-461
w2_ref = w2_test * np.random.uniform(0.9, 1.1, n)         # w2_Ref    draws 462-538
w2_pct = np.random.uniform(20, 40, n)                     # w2_%      draws 539-615
w3_test = np.random.uniform(0.8, 1.2, n)                  # w3_test   draws 616-692
w3_ref = w3_test * np.random.uniform(0.9, 1.1, n)         # w3_Ref    draws 693-769
w3_pct = np.random.uniform(10, 20, n)                     # w3_%      draws 770-846
part1 = [p, k, w1_test, w1_ref, w1_pct, w2_test, w2_ref, w2_pct, w3_test, w3_ref, w3_pct]
decimals1 = [5, 3, 5, 8, 8, 8, 8, 7, 8, 8, 7]

# ---- Rows 78-110: the 10 N-gly, 6 N-cc and 17 N-cr genes (PDF pages 9-10) ----
n = 33
rng = np.random.default_rng(2025)
k_base = rng.uniform(0.97, 1.04, n)                       # k* part 1 draws 0-32
k_extra = rng.uniform(0.0, 0.02, n)                       # k* part 2 draws 33-65
k = np.minimum(k_base + k_extra, 1.05)                    # k*, capped at 1.05
p = rng.uniform(0.3, 0.9, n)                              # p-value   draws 66-98
pct = rng.dirichlet([7, 2.5, 0.8], n)                     # w1_%, w2_%, w3_%  draws 99-305
w1_test = rng.uniform(0.02, 0.2, n)                       # w1_test   draws 306-338
w2_test = rng.uniform(0.03, 0.25, n)                      # w2_test   draws 339-371
w3_test = rng.uniform(0.05, 0.25, n)                      # w3_test   draws 372-404
w1_ref = rng.uniform(0.02, 0.2, n)                        # w1_Ref    draws 405-437
w2_ref = rng.uniform(0.03, 0.25, n)                       # w2_Ref    draws 438-470
w3_ref = rng.uniform(0.05, 0.25, n)                       # w3_Ref    draws 471-503
part2 = [p, k, w1_test, w1_ref, pct[:, 0], w2_test, w2_ref, pct[:, 1], w3_test, w3_ref,
         pct[:, 2]]
decimals2 = [8, 8, 8, 8, 9, 8, 8, 8, 8, 8, 8]

# ---- Write the 110 rows, each column rounded as printed ----
header = ["row", "p-value", "k*", "w1_test", "w1_Ref", "w1_%", "w2_test", "w2_Ref", "w2_%",
          "w3_test", "w3_Ref", "w3_%"]
with open("table_s2_generated.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(header)
    for i in range(77):
        writer.writerow([i + 1] + [round(float(col[i]), d) for col, d in zip(part1, decimals1)])
    for i in range(33):
        writer.writerow([78 + i] + [round(float(col[i]), d) for col, d in zip(part2, decimals2)])
```

- **Rows 1–77, seed 42.** One program draws 847 uniforms in order, 77 per column, and the blocks follow the table's columns left to right, except that k\* (draws 0–76) comes before p-value (77–153). Ranges: p-value 0.001–0.05, k\* 0.5–0.9, w1_test 0.05–0.15, w2_test 0.2–0.5, w3_test 0.8–1.2, w1_% 40–60, w2_% 20–40, w3_% 10–20.
- **Derived columns.** Each `_Ref` column is its `_test` column times a uniform factor: 0.8–1.0 for w1 and 0.9–1.1 for w2 and w3. w1_Ref uses w1_test rounded to its 5 printed decimals: with the rounded value all 77 cells reproduce, and with the unrounded value none do. w2_Ref and w3_Ref use the unrounded test values (77 of 77 each; 58 and 61 with the 8-decimal values).
- **Rows 78–110, seed 2025.** k\* is the sum of a uniform on 0.97–1.04 and a uniform on 0–0.02, capped at 1.05; the cap applies in 3 rows (TPIS, DPA, RPL4A). p-value is uniform on 0.3–0.9. The three `%` columns are one Dirichlet(7, 2.5, 0.8) draw per row, so they sum to 1. The `_test` and `_Ref` columns are independent uniforms on the same range for each w.
- **Printed precision.** Every value is rounded half-to-even (as `round`) to the column's decimals, and the PDF drops trailing zeros. Rows 1–77: p-value and w1_test 5 decimals, k\* 3, w2_% and w3_% 7, the rest 8. Rows 78–110: 8 decimals, w1_% 9.
- **The 11 k\* cells not reproduced.** In rows 6 (nad5), 11 (cox1), 12 (cox3), 15 (atp6), 22 (NDUS6), 31 (NDUA6), 36 (NDADB), 39 (NDUB9), 52 (SDH31), 60 (QCR71) and 63 (COX11) the printed k\* is the generated value plus 0.7, 0.4, 0.3, 1.0, 1.0, 1.0, 1.0, 0.6, 1.0, 0.7 and 1.0 (for example nad5: generated 0.562, printed 1.262). The other 10 columns of these rows reproduce.
- The paper does not say any of these values were generated.
- To run it and check it against the paper, see "How to reproduce".

## Published vs generated values

First and last rows of each block, and rows 6 (nad5) and 82 (TPIS), from `compare.csv` (`python readme_tables.py`). The other six value columns and all rows are in `compare.csv`.

<table>
<tr><th rowspan=2>row</th><th rowspan=2>Gene Group</th><th rowspan=2>Gene</th><th colspan=2>p-value</th><th colspan=2>k*</th><th colspan=2>w1_test</th><th colspan=2>w1_Ref</th><th colspan=2>w1_%</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>1</td><td>mt</td><td>nad1</td><td>0.00463</td><td>0.00463</td><td>0.65</td><td>0.65</td><td>0.14857</td><td>0.14857</td><td>0.13379136</td><td>0.13379136</td><td>55.9037239</td><td>55.9037239</td></tr>
<tr><td>2</td><td>mt</td><td>nad2</td><td>0.01856</td><td>0.01856</td><td>0.88</td><td>0.88</td><td>0.07421</td><td>0.07421</td><td>0.06793041</td><td>0.06793041</td><td>45.41664503</td><td>45.41664503</td></tr>
<tr><td>3</td><td>mt</td><td>nad3</td><td>0.00668</td><td>0.00668</td><td>0.793</td><td>0.793</td><td>0.11721</td><td>0.11721</td><td>0.1053136</td><td>0.1053136</td><td>48.77942841</td><td>48.77942841</td></tr>
<tr><td>6</td><td>mt</td><td>nad5</td><td>0.01721</td><td>0.01721</td><td>1.262</td><td>0.562</td><td>0.12282</td><td>0.12282</td><td>0.10515289</td><td>0.10515289</td><td>59.25296829</td><td>59.25296829</td></tr>
<tr><td>76</td><td>N-mt OXPHOS</td><td>ATP9</td><td>0.0081</td><td>0.0081</td><td>0.792</td><td>0.792</td><td>0.11311</td><td>0.11311</td><td>0.10216775</td><td>0.10216775</td><td>57.54944027</td><td>57.54944027</td></tr>
<tr><td>77</td><td>N-mt OXPHOS</td><td>ATP5H</td><td>0.02498</td><td>0.02498</td><td>0.809</td><td>0.809</td><td>0.12948</td><td>0.12948</td><td>0.11194728</td><td>0.11194728</td><td>54.70142088</td><td>54.70142088</td></tr>
<tr><td>78</td><td>N-gly</td><td>G3PC2</td><td>0.36584889</td><td>0.36584889</td><td>1.04996448</td><td>1.04996448</td><td>0.09220195</td><td>0.09220195</td><td>0.13155455</td><td>0.13155455</td><td>0.212169768</td><td>0.212169768</td></tr>
<tr><td>79</td><td>N-gly</td><td>PDK</td><td>0.5881374</td><td>0.5881374</td><td>1.01283231</td><td>1.01283231</td><td>0.16847241</td><td>0.16847241</td><td>0.06009436</td><td>0.06009436</td><td>0.781398111</td><td>0.781398111</td></tr>
<tr><td>80</td><td>N-gly</td><td>PFKA3</td><td>0.80277887</td><td>0.80277887</td><td>1.04322057</td><td>1.04322057</td><td>0.09717547</td><td>0.09717547</td><td>0.13583128</td><td>0.13583128</td><td>0.349791403</td><td>0.349791403</td></tr>
<tr><td>82</td><td>N-gly</td><td>TPIS</td><td>0.33622147</td><td>0.33622147</td><td>1.05</td><td>1.05</td><td>0.05180973</td><td>0.05180973</td><td>0.03110334</td><td>0.03110334</td><td>0.637347747</td><td>0.637347747</td></tr>
<tr><td>109</td><td>N-cr</td><td>RPS9C</td><td>0.63155299</td><td>0.63155299</td><td>1.03696496</td><td>1.03696496</td><td>0.06564646</td><td>0.06564646</td><td>0.07763886</td><td>0.07763886</td><td>0.850525867</td><td>0.850525867</td></tr>
<tr><td>110</td><td>N-cr</td><td>RPSaA</td><td>0.375028</td><td>0.375028</td><td>1.00061187</td><td>1.00061187</td><td>0.06775117</td><td>0.06775117</td><td>0.10263843</td><td>0.10263843</td><td>0.617761322</td><td>0.617761322</td></tr>
</table>

## Figure 4 compared with Table S2

Figure 4 ("Selection intensity parameter (k) estimated for individual genes in six functional categories [...] each gene is colored based on whether the P-value was above or below 0.05") plots one dot per gene. It is a raster image on page 42 of the article PDF. `make_overlays.py` reads its log-scale y axis from the 2.0 and 0.4 gridlines and looks for a dot of the colour that the table's p-value implies, within ±1.5 px (about ±0.5% of k) of each table k\* value, inside that gene group's column. As a control, it repeats the search with every value moved 3% up and down. Counts are from `figure_comparison.csv`.

| group | table k\* values | reproduced, with a dot | not reproduced, with a dot | dot clusters measured, without a table value | control (values moved ±3%) with a dot |
|---|---|---|---|---|---|
| mt | 17 | 13 of 13 | 4 of 4 | 0 of 17 | 5 of 34 |
| N-mt OXPHOS | 60 | 53 of 53 | 7 of 7 | 0 of 43 | 82 of 120 |
| N-gly | 10 | 10 of 10 | – | 0 of 7 | 11 of 20 |
| N-cc | 6 | 6 of 6 | – | 0 of 3 | 3 of 12 |
| N-cr | 17 | 17 of 17 | – | 0 of 7 | 21 of 34 |
| N-rand | 20 | – | 20 of 20 | 0 of 7 | 35 of 40 |

- **mt.** All 17 printed values have a dot at their height, and only 5 of the 34 moved control values do. The figure plots the table's values, including nad5 (1.262), cox3 (1.188) and atp6 (1.573) above 1, where the generated values are 0.562, 0.888 and 0.573.
- **N-mt OXPHOS.** All 60 have a dot. The 7 printed values above 1 (1.33 to 1.831) sit alone in the upper part of the panel and each has its dot. Below 0.9 the dots are dense enough that 82 of 120 control values also find one, so this part of the panel cannot tell the table's values from nearby ones.
- **N-gly, N-cc, N-cr and N-rand.** Every value has a dot of the P ≥ 0.05 colour near 1. The dots overlap, and the control finds dots as often, so these panels only show that the table and the figure agree in range and colour.
- The figure's P < 0.05 colour covers all 77 mt and N-mt OXPHOS dots, and P ≥ 0.05 covers the 53 others. This matches the table's p-values: 77 of 77 below 0.05 in rows 1–77, and 0 of 53 below 0.05 in rows 78–130.

## Figure overlays

The article is licensed CC BY-NC-ND 4.0, which does not allow adapted versions of its figures. So instead of drawing on Figure 4, this repository commits a replot. Red lines are Table S2 k\* values that the generator reproduces and blue lines are values it does not. Open circles are the dot centres measured in the published figure, in the figure's two P-value colours (`figure_points.csv`).

![Fig. 4: replotted from Table S2, with the dot positions measured in the published figure](overlays/figure_4_replot.png)

Fig. 4 of Tressel et al. 2026 (CC BY-NC-ND 4.0): no published pixels are shown. The replot uses Table S2's values and the dot positions measured from the figure.

## Blocks by seed

Two NumPy generators with one seed each. Built by `python readme_tables.py`.

| seed | generator | blocks | cells reproduced | draws used | where |
|---|---|---|---|---|---|
| 42 | NumPy legacy `RandomState` (`np.random.seed`) | 11 | 836 | 0-846 | rows 1-77 (mt, N-mt OXPHOS; PDF pages 5-9), all 11 value columns |
| 2025 | NumPy `Generator` PCG64 (`np.random.default_rng`) | 10 | 363 | 0-503 | rows 78-110 (N-gly, N-cc, N-cr; PDF pages 9-10), all 11 value columns |
| **total** | | **21** | **1199** | | |

Each seed's draws are used without a gap from draw 0, in one pass. The seed-42 blocks are 77 draws each because rows 1–77 are one block of genes. The seed-2025 blocks are 33 draws each, one per gene in N-gly, N-cc and N-cr together; the Dirichlet block uses 207 draws for 33 rows. The 20 N-rand rows are not part of either stream.

## Supporting observations

`python checks.py` (no generator needed):

1. **p-values.** In rows 1–77 every p-value lies between 0.00134 and 0.04862, so 77 of 77 are below 0.05. In rows 78–110 they lie between 0.336 and 0.894, and in the N-rand rows between 0.366 and 0.870.
2. **Site-class proportions.** The caption says the percentages show "the proportion of sites in each class". In rows 1–77 the three `%` columns sum to between 70.76 and 111.38 per row (mean 93.27). In rows 78–110 they sum to 1.000000 (fractions, not percentages). In the N-rand rows they sum to between 1.0009 and 1.0154.
3. **w3, the "positive selection" class.** w3_test is below 1 in 45 of 77 rows in rows 1–77, in 33 of 33 rows in rows 78–110 (range 0.053 to 0.247), and in 7 of 20 N-rand rows.
4. **Ref/test ratios.** In rows 1–77, w1_Ref/w1_test ranges from 0.803 to 0.998, and w2 and w3 from 0.902 to 1.100. These are the generator's factor ranges.
5. **k\* in rows 1–77.** 66 values lie between 0.502 and 0.895. The other 11 are the cells listed under "Finding".
6. **The Results' statistics.** From the printed table, 14 of 17 mt genes (82.4%) and 53 of 60 N-mt OXPHOS genes (88.3%) have k\* < 1 and p < 0.05, and N-mt OXPHOS k\* ranges from 0.502 to 1.831. This matches the text's "82%", "88%" and "0.502 to 1.831". With the 11 cells at their generated values, the counts would be 77 of 77, and k\* would range from 0.502 to 0.895.
7. **Printing.** None of the 1,210 cells in rows 1–110 ends in a trailing zero. 16 of the 220 N-rand cells do (for example `1.01657580`): those rows are printed to a fixed 8 decimals.
8. **Figure 4.** 130 of 130 printed k\* values have a dot at their height (see the section above).

## Not explained

- **Rows 111–130 (N-rand), all 220 cells.** Screened with `rngdetect screen` against the main index (34,246 streams from 1,105 seeds: NumPy legacy, MT19937 and PCG64, Python `random`, R, MATLAB and Stata), in four files of up to three columns. There were no hits; a positive control file (rows 78–97, p-value and w1_test) did hit. Inputs and outputs are under `screen/`. These rows differ in format (fixed 8 decimals), their proportions sum to slightly more than 1, and their w3 values lie between 0.84 and 1.40.
- **The 11 k\* cells.** The printed value is the generated value plus a multiple of 0.1. What produced the difference is not known.
- **Table S3** (RELAX on the concatenated datasets) holds 66 values with one to three significant digits, for example mt: p-value 0.001, k\* 0.83. They are too short to test against a generator, and we did not try to derive them from Table S2.

## Open checks

- Whether an earlier version of Table S2 exists, such as the first author's University of Texas at Austin dissertation. We did not search for one.
- Whether Figure 4's dense N-mt OXPHOS region and the near-1 panels match the table point for point. The published raster resolution does not settle this (see the control column).
- The HyPhy RELAX JSON outputs (`relax_results.json`, written by the authors' `run_relax_hyphy.sh`) are not in the authors' repository. They would show the program's own k, p-values and site classes for each gene.

## Technical notes

- The screen read the PDF one text line at a time, so for a value that wraps inside its cell it saw only the first line (`0.50391` for 0.50391255). For that reason the replay kit below lists those values as `floor()` of the generated value. Here the full cell text is compared, and every claimed cell matches under ordinary rounding.
- The screen's kit reproduced 810 values in 43 blocks, some of them duplicates. This repository extends that to every cell of rows 1–110, joins the blocks into the two programs above, and adds the derived `_Ref` columns, the capped k\* and the Dirichlet proportions, none of which the screen reported.
- `np.random.uniform(a, b)` in both APIs is `a + (b - a) * u`, with `u` the next double. `Generator.dirichlet` with these parameters draws three `standard_gamma` variates per row (Marsaglia–Tsang, with rejections), which is why 33 rows use 207 draws (99–305).

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-file screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | media-1.pdf [page 10], column 'p10 col@x1 | `rng = np.random.default_rng(2025)`, then `0.3 + 0.6 * rng.random(99)` | — | 86–98 | 13 of 13 |
| F1B2 | media-1.pdf [page 10], column 'p10 col@x2 | `rng = np.random.default_rng(2025)`, then `0.02 + 0.18 * rng.random(339)` | — | 326–338 | 13 of 13 |
| F1B3 | media-1.pdf [page 10], column 'p10 col@x2 | `rng = np.random.default_rng(2025)`, then `0.02 + 0.18 * rng.random(438)` | — | 425–437 | 13 of 13 |
| F1B4 | media-1.pdf [page 10], column 'p10 col@x3 | `rng = np.random.default_rng(2025)`, then `0.03 + 0.22 * rng.random(372)` | — | 359–371 | 13 of 13 |
| F1B5 | media-1.pdf [page 10], column 'p10 col@x3 | `rng = np.random.default_rng(2025)`, then `0.03 + 0.22 * rng.random(471)` | — | 458–470 | 13 of 13 |
| F1B6 | media-1.pdf [page 10], column 'p10 col@x4 | `rng = np.random.default_rng(2025)`, then `0.05 + 0.2 * rng.random(405)` | — | 392–404 | 13 of 13 |
| F1B7 | media-1.pdf [page 10], column 'p10 col@x5 | `rng = np.random.default_rng(2025)`, then `0.05 + 0.2 * rng.random(504)` | — | 491–503 | 13 of 13 |
| F2B1 | media-1.pdf [page 6], column 'p6 col@x144 | `np.random.seed(42)`, then `0.001 + 0.049 * np.random.random_sample(105)` | `rng(42)`, then `0.001 + 0.049 * rand(105, 1)` | 82–104 | 23 of 23 |
| F2B2 | media-1.pdf [page 6], column 'p6 col@x228 | `np.random.seed(42)`, then `0.05 + 0.1 * np.random.random_sample(182)` | `rng(42)`, then `0.05 + 0.1 * rand(182, 1)` | 159–181 | 23 of 23 |
| F2B3 | media-1.pdf [page 6], column 'p6 col@x309 | `np.random.seed(42)`, then `40 + 20 * np.random.random_sample(336)` | `rng(42)`, then `40 + 20 * rand(336, 1)` | 313–335 | 23 of 23 |
| F2B4 | media-1.pdf [page 6], column 'p6 col@x349 | `np.random.seed(42)`, then `0.2 + 0.3 * np.random.random_sample(413)` | `rng(42)`, then `0.2 + 0.3 * rand(413, 1)` | 390–412 | 23 of 23 |
| F2B5 | media-1.pdf [page 6], column 'p6 col@x430 | `np.random.seed(42)`, then `20 + 20 * np.random.random_sample(567)` | `rng(42)`, then `20 + 20 * rand(567, 1)` | 544–566 | 23 of 23 |
| F2B6 | media-1.pdf [page 6], column 'p6 col@x471 | `np.random.seed(42)`, then `0.8 + 0.4 * np.random.random_sample(644)` | `rng(42)`, then `0.8 + 0.4 * rand(644, 1)` | 621–643 | 23 of 23 |
| F2B7 | media-1.pdf [page 6], column 'p6 col@x556 | `np.random.seed(42)`, then `10 + 10 * np.random.random_sample(798)` | `rng(42)`, then `10 + 10 * rand(798, 1)` | 775–797 | 23 of 23 |
| F2B8 | media-1.pdf [page 6], column 'p6 col@x144 | `np.random.seed(42)`, then `0.001 + 0.049 * np.random.random_sample(93)` | `rng(42)`, then `0.001 + 0.049 * rand(93, 1)` | 82–92 | 11 of 11 |
| F3B1 | media-1.pdf [page 7], column 'p7 col@x144 | `np.random.seed(42)`, then `0.001 + 0.049 * np.random.random_sample(128)` | `rng(42)`, then `0.001 + 0.049 * rand(128, 1)` | 105–127 | 23 of 23 |
| F3B2 | media-1.pdf [page 7], column 'p7 col@x228 | `np.random.seed(42)`, then `0.05 + 0.1 * np.random.random_sample(205)` | `rng(42)`, then `0.05 + 0.1 * rand(205, 1)` | 182–204 | 23 of 23 |
| F3B3 | media-1.pdf [page 7], column 'p7 col@x309 | `np.random.seed(42)`, then `40 + 20 * np.random.random_sample(359)` | `rng(42)`, then `40 + 20 * rand(359, 1)` | 336–358 | 23 of 23 |
| F3B4 | media-1.pdf [page 7], column 'p7 col@x349 | `np.random.seed(42)`, then `0.2 + 0.3 * np.random.random_sample(436)` | `rng(42)`, then `0.2 + 0.3 * rand(436, 1)` | 413–435 | 23 of 23 |
| F3B5 | media-1.pdf [page 7], column 'p7 col@x430 | `np.random.seed(42)`, then `20 + 20 * np.random.random_sample(590)` | `rng(42)`, then `20 + 20 * rand(590, 1)` | 567–589 | 23 of 23 |
| F3B6 | media-1.pdf [page 7], column 'p7 col@x471 | `np.random.seed(42)`, then `0.8 + 0.4 * np.random.random_sample(667)` | `rng(42)`, then `0.8 + 0.4 * rand(667, 1)` | 644–666 | 23 of 23 |
| F3B7 | media-1.pdf [page 7], column 'p7 col@x556 | `np.random.seed(42)`, then `10 + 10 * np.random.random_sample(821)` | `rng(42)`, then `10 + 10 * rand(821, 1)` | 798–820 | 23 of 23 |
| F3B8 | media-1.pdf [page 7], column 'p7 col@x187 | `np.random.seed(42)`, then `0.5 + 0.4 * np.random.random_sample(51)` | `rng(42)`, then `0.5 + 0.4 * rand(51, 1)` | 39–50 | 12 of 12 |
| F3B9 | media-1.pdf [page 7], column 'p7 col@x144 | `np.random.seed(42)`, then `0.001 + 0.049 * np.random.random_sample(128)` | `rng(42)`, then `0.001 + 0.049 * rand(128, 1)` | 116–127 | 12 of 12 |
| F3B10 | media-1.pdf [page 7], column 'p7 col@x187 | `np.random.seed(42)`, then `0.5 + 0.4 * np.random.random_sample(51)` | `rng(42)`, then `0.5 + 0.4 * rand(51, 1)` | 39–50 | 12 of 12 |
| F3B11 | media-1.pdf [page 7], column 'p7 col@x228 | `np.random.seed(42)`, then `0.05 + 0.1 * np.random.random_sample(194)` | `rng(42)`, then `0.05 + 0.1 * rand(194, 1)` | 186–193 | 8 of 8 |
| F4B1 | media-1.pdf [page 8], column 'p8 col@x144 | `np.random.seed(42)`, then `0.001 + 0.049 * np.random.random_sample(151)` | `rng(42)`, then `0.001 + 0.049 * rand(151, 1)` | 128–150 | 23 of 23 |
| F4B2 | media-1.pdf [page 8], column 'p8 col@x228 | `np.random.seed(42)`, then `0.05 + 0.1 * np.random.random_sample(228)` | `rng(42)`, then `0.05 + 0.1 * rand(228, 1)` | 205–227 | 23 of 23 |
| F4B3 | media-1.pdf [page 8], column 'p8 col@x309 | `np.random.seed(42)`, then `40 + 20 * np.random.random_sample(382)` | `rng(42)`, then `40 + 20 * rand(382, 1)` | 359–381 | 23 of 23 |
| F4B4 | media-1.pdf [page 8], column 'p8 col@x349 | `np.random.seed(42)`, then `0.2 + 0.3 * np.random.random_sample(459)` | `rng(42)`, then `0.2 + 0.3 * rand(459, 1)` | 436–458 | 23 of 23 |
| F4B5 | media-1.pdf [page 8], column 'p8 col@x430 | `np.random.seed(42)`, then `20 + 20 * np.random.random_sample(613)` | `rng(42)`, then `20 + 20 * rand(613, 1)` | 590–612 | 23 of 23 |
| F4B6 | media-1.pdf [page 8], column 'p8 col@x471 | `np.random.seed(42)`, then `0.8 + 0.4 * np.random.random_sample(690)` | `rng(42)`, then `0.8 + 0.4 * rand(690, 1)` | 667–689 | 23 of 23 |
| F4B7 | media-1.pdf [page 8], column 'p8 col@x556 | `np.random.seed(42)`, then `10 + 10 * np.random.random_sample(844)` | `rng(42)`, then `10 + 10 * rand(844, 1)` | 821–843 | 23 of 23 |
| F4B8 | media-1.pdf [page 8], column 'p8 col@x144 | `np.random.seed(42)`, then `0.001 + 0.049 * np.random.random_sample(151)` | `rng(42)`, then `0.001 + 0.049 * rand(151, 1)` | 135–150 | 16 of 16 |
| F4B9 | media-1.pdf [page 8], column 'p8 col@x187 | `np.random.seed(42)`, then `0.5 + 0.4 * np.random.random_sample(74)` | `rng(42)`, then `0.5 + 0.4 * rand(74, 1)` | 60–73 | 13 of 13 |
| F4B10 | media-1.pdf [page 8], column 'p8 col@x228 | `np.random.seed(42)`, then `0.05 + 0.1 * np.random.random_sample(225)` | `rng(42)`, then `0.05 + 0.1 * rand(225, 1)` | 213–224 | 12 of 12 |
| F5B1 | media-1.pdf [page 9], column 'p9 col@x144 | `rng = np.random.default_rng(2025)`, then `0.3 + 0.6 * rng.random(86)` | — | 66–85 | 20 of 20 |
| F5B2 | media-1.pdf [page 9], column 'p9 col@x228 | `rng = np.random.default_rng(2025)`, then `0.02 + 0.18 * rng.random(326)` | — | 306–325 | 20 of 20 |
| F5B3 | media-1.pdf [page 9], column 'p9 col@x268 | `rng = np.random.default_rng(2025)`, then `0.02 + 0.18 * rng.random(425)` | — | 405–424 | 20 of 20 |
| F5B4 | media-1.pdf [page 9], column 'p9 col@x349 | `rng = np.random.default_rng(2025)`, then `0.03 + 0.22 * rng.random(359)` | — | 339–358 | 20 of 20 |
| F5B5 | media-1.pdf [page 9], column 'p9 col@x390 | `rng = np.random.default_rng(2025)`, then `0.03 + 0.22 * rng.random(458)` | — | 438–457 | 20 of 20 |
| F5B6 | media-1.pdf [page 9], column 'p9 col@x471 | `rng = np.random.default_rng(2025)`, then `0.05 + 0.2 * rng.random(392)` | — | 372–391 | 20 of 20 |
| F5B7 | media-1.pdf [page 9], column 'p9 col@x513 | `rng = np.random.default_rng(2025)`, then `0.05 + 0.2 * rng.random(491)` | — | 471–490 | 20 of 20 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `table_s2.csv` | Table S2 transcribed from the supplement: 130 rows, the paper's column names, PDF page per row |
| `transcribe_table_s2.py` | writes `table_s2.csv` from `sources/media-1.pdf` (PyMuPDF) |
| `replay.py` | regenerates rows 1–110 with NumPy and compares every cell; writes `compare.csv` |
| `compare.csv` | published, generated and diff for every cell of Table S2 |
| `checks.py` | consistency checks that need no generator |
| `make_overlays.py` | measures Figure 4's dots and compares them with Table S2; writes the files below |
| `fetch_sources.py` | downloads the published PDF that the figure scripts read into `sources/` (public PMC Open Access copy, SHA-256 checked); the scripts call it themselves |
| `figure_points.csv`, `figure_comparison.csv` | measured dot centres; counts per gene group |
| `overlays/figure_4_replot.png` | replot of Table S2's k\* with the measured dot positions |
| `readme_tables.py` | prints this README's comparison and blocks-by-seed tables from `compare.csv` |
| `screen/` | `rngdetect screen` inputs and outputs for the N-rand rows and the positive control |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py   # first downloads what it reads into sources/ (fetch_sources.py)
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Funding sources list). "This work was supported by grants from the National Science Foundation (DEB-1853010 and DEB-1853024) to MW, RJ, and TR, the Texas Ecological Laboratory Program (EcoLab) to RJ, TR, and I-SC, the Sidney F. and Doris Blake Professorship in Systematic Botany to RJ, the University of Texas at Austin Graduate School Continuing Fellowship to LGT, NIH R35GM142836 and EDGE–NSF IOS-2421661 to JCH, the CNPq (Research Productivity Fellowship no. 308244/2018–4; Universal no. 422325/2018–0), FAPESB (Universal no. APP0037/2016), and UFBA PROQUAD program to DC."
