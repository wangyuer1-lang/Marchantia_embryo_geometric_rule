# Division plane vs outer epidermal surface, *Arabidopsis* 16-cell embryos

Same question and same pipeline as the sibling folder
`division_plane_vs_epidermis_16cell/` (*Marchantia*): the angle between each
8-to-16 division plane and the embryo's outer surface, scoring **periclinal**
(plane parallel to the surface, an inner cell is produced) against
**anticlinal** (plane perpendicular, both daughters stay in the outer layer).

Convention: **0 deg = periclinal, 90 deg = anticlinal.**

Created 2026-08-17.

---

## 1. What was analysed

All 9 `At_Embryo_16cell_*` specimens in
`Lineage_Builder_Project\3D_Mesh_Database\01_specimens`, minus
`At_Embryo_16cell_Col_007`, which you excluded for segmentation quality.
**8 embryos, 64 division events.**

Every one of the 8 meshes carries exactly 16 clean labels, so unlike the
Marchantia series nothing had to be excluded as an impurity and no `_cleaned`
variant was needed (`mesh_selection.json`). Cell volumes are in um3 here, since
these specimens do have a recorded voxel size.

## 2. Lineage first, then the wall

Every embryo got a lineage tree from **your own tool**, run headlessly:
`plant_cell_lineage_builder_v11_clean`, `engine.build_tree_bidirectional`
(`01_build_lineages.py`). No specimen in this series has a saved session, so no
manual Zone constraints were applied. All 8 builds converged and all 8 trees are
balanced, giving 8 terminal sister pairs each.

Cross-checks against what was already stored in the specimen folders:

- `Col0_654`, `Col0_671` (`results_bidirectional_topdown.txt`): **8/8 pairs match**.
- `Col0_570` (`results_topdown.txt`, the older top-down method): **8/8 match**.
- `Col_001` (`results_topdown.txt`): 6/8. The old top-down file pairs
  `229+236` and `230+235`; the current bidirectional method pairs `229+230` and
  `235+236`. The geometry test below supports the new pairing.

### The pairing was checked independently, and it holds

At 16 cells the *Arabidopsis* embryo proper is 8 protoderm cells over 8 inner
cells, so the true lineage must be a perfect matching between the outer set and
the inner set. `_diag_pairing.py` computes, without touching the lineage engine,
the best perfect outer-to-inner matching under two independent objectives:
largest shared wall area, and smallest angle between that wall and the outer
cell's own free surface.

- The reconstructed lineage equals the **maximum-shared-wall-area matching 8/8
  in all 8 embryos**, including the two contested `Col_001` pairs.
- The two objectives agree with each other 8/8 in 7 embryos and 6/8 in
  `Col0_595`, where the lineage follows the wall-area matching.

## 3. How the angle is measured

Identical to the Marchantia folder. Division-plane normal from the REAL shared
wall (PCA smallest axis of the wall points, the method of
`revise\realwall_angles.py`); epidermal direction from the area-weighted mean
outward normal of the mother's exterior triangles within one mother-radius of
the wall surface; angle = `arccos |n_w . n_s|`.

> **This series is what exposed a bug in the first version of the method.** The
> local surface patch used to be selected by distance to the wall's *centroid*.
> A division wall is curved, and the mean of a curved wall's points sits inside
> its curvature rather than on the wall. The Arabidopsis protoderm is a thin,
> strongly curved shell, so the cap directly above the wall was 5.5 to 9 um from
> that centroid against a 6.0 um radius: it was excluded, only a splayed rim
> survived, and a genuinely 17 deg periclinal wall was reported as 55 deg. It
> also swept in the inner daughter's small basal exposure, which sits at 89.6
> deg to the wall. Measuring distance to the **nearest wall point** is
> curvature-proof and drops the far-side exposure by itself. The Marchantia
> results were recomputed with the fix and moved by a median of 2.9 deg.

One caveat specific to *Arabidopsis*: the suspensor is not part of these meshes,
so the embryo proper's basal face counts as exterior. Four of the eight inner
cells per embryo reach that face and keep 6 to 10 % of their surface exposed.
That face is included in the mother's exterior and adds a few degrees; the
column `angle_outer_daughter_deg`, which uses only the protoderm daughter's own
free surface, is on average 3.8 deg lower (max 10.4) and changes no call.

## 4. Result

```
median angle        14.4 deg   (IQR 3.4 - 22.8, range 0.6 - 28.0)

periclinal  (< 30 deg)   64   100.0%   median 14.4 deg
oblique   (30 - 60 deg)    0     0.0%
anticlinal  (> 60 deg)     0     0.0%
```

**Every one of the 64 divisions is periclinal, in every embryo, 8 out of 8.**

| embryo | divisions | periclinal | median angle | range |
|---|---|---|---|---|
| Col0_570 | 8 | 8 | 15.8 | 1.5 - 28.0 |
| Col0_577 | 8 | 8 | 11.5 | 0.6 - 22.4 |
| Col0_595 | 8 | 8 | 13.2 | 1.4 - 24.8 |
| Col0_632 | 8 | 8 | 14.4 | 3.1 - 26.1 |
| Col0_654 | 8 | 8 | 13.8 | 3.6 - 28.0 |
| Col0_671 | 8 | 8 | 13.2 | 2.2 - 22.2 |
| Col_001 | 8 | 8 | 13.3 | 2.2 - 25.6 |
| Col_004 | 8 | 8 | 12.9 | 2.2 - 27.0 |

The per-embryo medians span only 11.5 to 15.8 deg. This is the dermatogen
transition and the measurement reproduces it: the walls form one continuous
shell just below the surface (`qc_renders\*_walls.png`) and the 8 inner
daughters form a compact core (`qc_renders\*_buried_cells.png`).

### Why the Arabidopsis distribution has two bands

The violin is bimodal, and the split is exactly 4 + 4 inner cells per embryo:

| | n | median angle | free surface of the inner daughter |
|---|---|---|---|
| inner daughter fully enclosed | 28 | 3.1 deg (0.6 - 10.8) | 0.001 |
| inner daughter reaches the basal face | 36 | 22.3 deg (3.6 - 28.0) | 0.083 |

`_diag_exposed_patches.png` shows what that second group is: the free patches of
those four cells form **one flat cross-shaped area at a single pole**, where the
four lower-tier inner cells meet. That is the face the suspensor and hypophysis
attach to. The suspensor is not in these meshes, so that face counts as free
surface, and the mother's surface patch then mixes the lateral protoderm cap
with a flat face pointing about 90 deg away. The mean surface normal is pulled
toward it and the angle rises.

How much of the split is that artefact: `10_seal_attachment_face.py` finds the
face and removes it from the epidermal surface, then re-measures everything
(`sealed_face_comparison.csv`). The face is located with no per-specimen tuning:
seed on the free triangles of cells classified inner, then grow over neighbouring
free triangles while the outward normal stays within 35 deg of the seed patch's
mean normal. Because the face is flat, growth stops by itself at the rim. It
covers 4.5 to 7.3 % of the free surface (16.3 % on `Col0_654`, whose mesh gaps
make all eight inner cells read as exposed).

| Arabidopsis | median | range |
|---|---|---|
| as measured | 14.4 deg | 0.6 - 28.0 |
| attachment face sealed | 7.6 deg | 0.6 - 19.8 |

The 57 divisions whose mother touches the face shift by -5.7 deg; the other 7 do
not move at all. **Sealing shrinks the gap between the two bands from 19.2 to
11.7 deg but does not close it** (enclosed group stays at 3.1 deg, basal group
22.3 -> 14.8 deg). Measuring instead against only the protoderm daughter's own
free surface (`angle_outer_daughter_deg`) gives the same 11.7 deg.

So roughly 40 % of the separation is the missing suspensor, and the remaining
12 deg is real: the basal-tier periclinal walls genuinely sit more obliquely to
the protoderm above them than the apical-tier ones do.

Sealing is applied to *Arabidopsis* only. The *Marchantia* meshes are whole
embryos with no detached organ, so there is no attachment face; running the
detector on them grows over ordinary curved surface instead
(`_diag_sealed_face.png`, middle and right panels) and must not be used. With
the detector restricted, *Marchantia* is unchanged to the last decimal.

Two consequences worth knowing:

- `Col0_654` contributes 0 + 8 rather than 4 + 4, because its watershed-line
  mesh makes all eight inner cells read as exposed. That is the same artefact
  described in section 5, and it is why its band split differs.
- If the bimodality is distracting for a figure, `angle_outer_daughter_deg` is
  the cleaner reference for *Arabidopsis*: all 64 events, median 11.4 deg,
  range 0.6 - 19.8. Do not use that column for *Marchantia*, where the two
  daughters of an anticlinal division are equivalent and picking one is
  arbitrary.

Either way every division stays far below any periclinal threshold, so no
conclusion changes.

## 5. Validation

Full output in `validation_report.txt`.

- Outward normals point outward: mean dot with the radial direction +0.90 to
  +0.93 and 99.3 to 99.9 % of exterior triangles in seven embryos. `Col0_654` is
  the exception at +0.74 / 90.5 %, because its label volume has a one-voxel
  watershed line between every pair of cells, so some inter-cell gap surface is
  counted as exterior. That also explains why its inner cells keep 10 to 22 % of
  their surface "exposed" while the other embryos' sit at 0 to 9 %, and why the
  burial count for `Col0_654` is 0. **Its angles are unaffected**: median
  13.8 deg, range 3.6 - 28.0, indistinguishable from the other seven.
- Wall PCA normal vs area-weighted wall normal: median difference 0.9 deg,
  max 5.6 deg.
- Local patch vs whole mother patch: median 0.00 deg (at one mother-radius the
  two coincide for these small wedge-shaped mothers). Vs the protoderm
  daughter's own surface: median 3.8 deg. Vs the radial direction: median
  8.5 deg. **All four estimators give the same call on 100 % of events.**
- Patch-radius sensitivity: stable from 1.0 to 2.0 mother-radii (median
  difference 0.00 deg). At 0.5 it collapses (42 % of calls change), because the
  Arabidopsis protoderm cell is thin and half a mother-radius no longer reaches
  the cap. **Do not reduce the radius below one mother-radius for this species.**
- The burial cross-check cannot separate classes here, and should not: all 64
  divisions are periclinal, so both the fully buried and the basally exposed
  inner daughters belong to the same class.

## 6. Arabidopsis vs Marchantia

Both series were measured with the identical pipeline, so the angles are
directly comparable (`06_compare_species.py`, `species_comparison.txt`,
`figures\fig6_species_comparison.png`, `species_comparison_events.csv`).

**Violin version:** `09_plot_violin.R` (R 4.5.2, ggplot2). Angle distribution
only, with no periclinal / oblique / anticlinal labelling.

It plots `angle_sealed_deg`, the angle measured after the suspensor attachment
face is excluded from the epidermal surface (see "Why the Arabidopsis
distribution has two bands" below). *Marchantia* has no such face, so its values
are identical to `angle_deg`. Plotted medians: *Marchantia* 74.0 deg,
*Arabidopsis* 7.6 deg (range 0.6 - 19.8). Section 4 and the section 6 table
quote the as-measured `angle_deg` instead, which is why *Arabidopsis* reads
14.4 deg there.

- The script **is** `second_division_angle_analysis\plot_second_division_angle_distribution.R`
  with only the data, the group names, the colors and the output names
  changed. Every theme, geom, scale, coord and `ggsave` setting is left as it is
  there, so nothing about the drawing is hand-tuned. Verified against the
  reference SVG: same canvas (226.77 x 147.40 pt), same panel (x axis 189.71 pt,
  y axis 129.96 pt) and same stroke width (0.64 pt).
- Outputs PNG, PDF and SVG, because that is what the reference script writes.
- **Marchantia `#D9700E`**, and Marchantia on the left, from the thesis slides
  (`thesis\thesis_2026\silde\plot_marchantia_vs_arabidopsis_dtheta_slide.R`).
- **Arabidopsis `#009E73`**, from
  `statistics_code\fig3_third_vs_second_division_angle_analysis\plot_third_scatter_with_arabidopsis.R`.
- **Shape marks what the division did**: triangle = it put one daughter inside
  the embryo ("inner cell formed"), circle = both daughters stayed on the
  surface ("no inner cell"). That is measured from the mesh (see below), not
  derived from the angle.

`figures\fig7_violin_species.png` / `.pdf` / `.svg`, 80 x 52 mm.

For a slide version, run
`thesis\thesis_2026\silde\plot_marchantia_vs_arabidopsis_dtheta_slide.R`
against `species_comparison_events.csv` the same way, rather than rescaling this
one by hand.

### The inner / outer call

`08_inner_outer_label.py`. A cell is **inner** if less than 10 % of its surface
is free, that is, if it is enclosed by other cells. Outer cells keep 13 to 58 %
of their surface free in these two series, so the two groups are separated by a
gap of 0.12 to 0.39 in every single embryo. Per-cell values are in
`inner_outer_by_cell.csv`; the per-division columns added to
`species_comparison_events.csv` are `daughter_a_inner`, `daughter_b_inner`,
`n_inner_daughters` (0, 1 or 2) and `outcome` ("inner cell formed" / "no inner
cell"). No division in either series put both daughters inside, so
`n_inner_daughters` is only ever 0 or 1 here.

The contact tolerance for this call is 2.0 triangle spacings, wider than the 1.2
the angle measurement uses. The angle needs a tight test so no wall triangle is
mistaken for free surface; the inner/outer call needs a loose one, because a
small gap between neighbouring cells otherwise reads as free surface.
`Col0_654`, whose label volume carries a one-voxel watershed line between every
pair of cells, gave its enclosed cells 0.100 to 0.223 at 1.2, against 0.003 to
0.103 in its sibling `Col0_570`; at 2.0 it falls in line (0.012 to 0.099) and no
other embryo moves. The angle pipeline is untouched.

Counts:

| | no inner cell | inner cell formed |
|---|---|---|
| *Marchantia* | 60 | 19 |
| *Arabidopsis* | 0 | 64 |

**The two Marchantia lobes are exactly the two outcomes.** The 19 divisions that
form an inner cell span 4.3 to 37.4 deg, the 60 that do not span 45.7 to 89.4
deg, and nothing falls in between, even though the inner/outer call never sees
the angle. *Arabidopsis* has only one outcome: all 64 divisions form an inner
cell, and all sit between 0.6 and 28.0 deg.

> **Palette note.** Figures 1 to 6 color points by division orientation
> (`#56B4E9` periclinal, `#D55E00` anticlinal); figure 7 colors by species
> (`#D9700E` Marchantia, `#009E73` Arabidopsis). The two oranges are close
> enough to read as the same ink, so if both encodings appear in one manuscript,
> recolor the orientation classes or drop them.

| | *Arabidopsis* | *Marchantia* |
|---|---|---|
| embryos / events | 8 / 64 | 10 / 79 |
| median angle | 14.4 deg | 74.0 deg |
| IQR | 3.4 - 22.8 | 47.7 - 82.9 |
| periclinal | 64 (100 %) | 18 (22.8 %) |
| oblique | 0 | 8 (10.1 %) |
| anticlinal | 0 | 53 (67.1 %) |
| periclinal per embryo | 8 of 8, every embryo | 1.8 of 8, range 0 - 4 |
| spread of per-embryo medians | 4.4 deg | 65.8 deg |

Mann-Whitney on the angle: U = 606, p = 6.2e-15.

The contrast is not just in the mean but in the **reproducibility**. In
*Arabidopsis* the 8-to-16 round is a single stereotyped periclinal event
repeated eight times in every embryo, with a between-embryo spread of 4 deg. In
*Marchantia* the same round is predominantly anticlinal, and how many periclinal
divisions occur varies from 0 to 4 between embryos, so three of the ten embryos
are still a single cell layer while two already have an inner cell group.

Read with care: this compares one *Arabidopsis* stage that is defined by a
periclinal division against a *Marchantia* stage binned by cell count, so part
of the *Marchantia* spread may be staging within the "16-cell" bin rather than
variability at a fixed point in development.

## 7. Files

```
00_pick_meshes.py            choose the canonical mesh per specimen
01_build_lineages.py         run your lineage builder headlessly on all 8 embryos
02_measure_angles.py         real-wall normal, epidermal surface normal, angle
03_validate.py               the checks in section 5
04_summary_and_figures.py    tables, PC1 position, figures 1 to 5
05_render_qc.py              3D renders
06_compare_species.py        the comparison in section 6
08_inner_outer_label.py      inner / outer call per cell, from the mesh only
09_plot_violin.R             violin figure, their script with the data swapped
10_seal_attachment_face.py   exclude the suspensor attachment face, re-measure
_diag_pairing.py             the independent pairing test in section 2
_diag_layers.png             the 8 outer / 8 inner architecture of Col0_570
_diag_local_patch.png        the patch-selection bug, before the fix

division_plane_vs_epidermis_last_division.csv     THE RESULT, 64 rows
division_plane_vs_epidermis_all_divisions.csv     all 120 divisions incl. earlier rounds
per_embryo_summary.csv, summary.txt, validation_report.txt
species_comparison.txt, species_comparison_events.csv
inner_outer_by_cell.csv                            free-surface fraction per cell
sealed_face_comparison.csv                         angle before vs after sealing
_diag_exposed_patches.png                          where the exposed inner cells reach the surface
_diag_sealed_face.png                              what the sealing detector selected
figures/fig1..fig5, fig6_species_comparison, fig7 violin  (png + svg)
qc_renders/<specimen>_walls.png, _buried_cells.png, _methods_example.png
lineage/<specimen>.json                            tree and sister pairs
```

Colors as in the Marchantia folder: periclinal `#56B4E9`, oblique `#999999`,
anticlinal `#D55E00`, chosen to avoid the `#E69F00` / `#0072B2` pair reserved for
epibasal / hypobasal.

Note on figures 1 to 5: they are generated by the shared script and therefore
still carry the three-class legend and the per-class panels, which here are
degenerate because everything falls in one class. Figure 6 is the informative
one for this series.

The supplementary body-axis column is **not** the apical-basal axis for
*Arabidopsis*. The suspensor is not in the mesh, so nothing identifies the basal
pole, and these embryos are nearly isotropic anyway (PC1 anisotropy 1.08), so
PC1 is weakly defined. Read that column as position along the embryo's own
longest axis with undetermined polarity.
