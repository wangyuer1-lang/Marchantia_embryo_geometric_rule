# Figure 4d / 4e, Table 4 and periclinal-division angles — data and plotting code

Each folder contains the data behind one panel (Excel) and a script that draws
the panel from that Excel file alone.

```
fig4d_equal_angle_percentile/
    fig4d_data.xlsx        data behind panel d
    plot_fig4d.py          draws panel d
    fig4d.png              reference output
fig4e_area_difference_beta/
    fig4e_data.xlsx        data behind panel e
    plot_fig4e.py          draws panel e
    make_fig4e_data.py     (optional) rebuilds fig4e_data.xlsx from the raw data
    fig4e.png              reference output
table4_flat_plane_violin/
    table4_data.xlsx       data behind Table 4 (flat-plane method, n = 105)
    plot_table4_violin.py  draws Table 4 as violin plots
    make_table4_data.py    (optional) rebuilds table4_data.xlsx from flat_plane_summary_105.csv
    table4_violin.png      reference output
periclinal_angle_violin/
    periclinal_angle_data.xlsx    data behind the Marchantia vs Arabidopsis violin plot
    plot_periclinal_violin.py     draws it
    make_periclinal_data.py       (optional) rebuilds the Excel file from the 16-cell workbooks
    periclinal_angle_violin.png   reference output
```

Requirements: Python 3 with `numpy`, `pandas`, `openpyxl`, `matplotlib`, `scipy`
(`tifffile` is also needed for `make_fig4e_data.py`).

```bash
python fig4d_equal_angle_percentile/plot_fig4d.py              # show
python fig4d_equal_angle_percentile/plot_fig4d.py -o fig4d.pdf # save
python fig4e_area_difference_beta/plot_fig4e.py -o fig4e.pdf
python table4_flat_plane_violin/plot_table4_violin.py -o table4.pdf
python table4_flat_plane_violin/plot_table4_violin.py --groups At Mp   # Arabidopsis and Marchantia only
python periclinal_angle_violin/plot_periclinal_violin.py -o periclinal.pdf
```

## Panel d — percentile within equal-angle planes

`fig4d_data.xlsx`

| sheet | column | meaning |
|---|---|---|
| data | series | which curve the row belongs to |
| | cell_id | mother cell (sheet name in the simulation workbook) |
| | percentile | plotted value: fraction of candidate planes at about the same angle from the minimum-area plane whose area excess is ≤ that of the observed plane |
| | alpha_real_deg | angle between the observed plane and the minimum-area plane (deg) |
| | delta_area_real | area excess of the observed plane over the minimum-area plane (pixel²) |
| series | series, label, color, n | legend label, line color and number of cells for each curve |

The KS statistics in the legend (D, p) are computed by the script from `percentile`.

## Panel e — area difference and fitted inverse temperature β

`fig4e_data.xlsx`

| sheet | column | meaning |
|---|---|---|
| data | stage | `2cell` (n = 30) or `4cell` (n = 48: upper 24 + lower 24, pooled) |
| | cell_id | mother cell |
| | mother_volume_voxels | mother-cell volume V (voxels) |
| | area_closest | area of the candidate plane closest in orientation to the observed plane |
| | area_min | smallest candidate-plane area |
| | delta | plotted value: (area_closest − area_min) / V^(2/3) |
| fit | stage, n, beta | fitted inverse temperature β for each stage |
| | label, point_color, path_color, fit_color | legend label and colors |

Candidate planes pass through the mother-cell centroid. The model curve is the
cumulative distribution of p(Δ) ∝ 1 / (1 + exp(βΔ)) normalised on 0 ≤ Δ ≤ 1;
β is fitted by least squares to the empirical cumulative distribution
(β = 10.42 for the 2-cell stage, 16.53 for the 4-cell stage).

## Table 4 — flat-plane method (n = 105), as violin plots

`table4_data.xlsx`

| sheet | column | meaning |
|---|---|---|
| data | cell_id, group | mother cell and its group (At, Mp, type1, type2) |
| | angle_a_deg | angle (°) between the observed division plane and the minimum-area flat plane through the whole mother-cell centroid |
| | percentile_a | area percentile (%) of the observed plane among all 37 × 37 = 1369 directions, same centroid |
| | angle_c_deg, percentile_c | same, with the plane through the centroid of the observed division-wall mesh |
| groups | group, label, color | plotting order, axis label and point color |
| summary | group, n, metric, median, q1, q3 | the medians and IQRs reported in Table 4 |

Each panel shows a violin (kernel density, cut at the data range), a box plot
(median, IQR, whiskers at 1.5 × IQR) and every cell as a jittered point.

## Periclinal divisions — angle to the minimum-area plane (Marchantia vs Arabidopsis)

`periclinal_angle_data.xlsx`

| sheet | column | meaning |
|---|---|---|
| data | species | `Marchantia` (n = 15) or `Arabidopsis` (n = 30), 16-cell cells with periclinal (inner/outer) divisions |
| | cell_id | cell (sheet name in the simulation workbook) |
| | angle_deg | plotted value: angle (°, 0–90) between the observed division plane and the minimum-area plane among the 37 × 37 candidate planes through the mother-cell centroid |
| species | species, color | plotting order and point color |

The angles are identical to those in `pericinal_cell_division.xlsx` (stored there in radians).
