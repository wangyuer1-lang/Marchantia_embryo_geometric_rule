# Data and code: geometric control of early embryo divisions in *Marchantia polymorpha*

Wang Y, Osada A, Kimata Y, Kamamoto N, Matsushita K, Fujimoto K, Ueda M. Manuscript submitted to *New Phytologist* (2026).

This package contains the processed data and the analysis and plotting code behind Figures 1–7 and Supporting Information Figures S1–S6. It was assembled on 26 November 2026; the Fig. S6 files were added on 7 December 2026 and the supplementary video files (`SupplementaryVideos/`) on 22 December 2026.

## Folder structure

| Folder | Contents |
|---|---|
| `Fig1/` … `Fig7/`, `FigS1/` … `FigS6/` | One folder per figure. `data/` holds the tables used for plotting; `code/` holds the scripts that compute and plot them. Subfolders are named after the panels (e.g. `3e_fourth_division_vs_surface`). |
| `shared/meshes/` | Three-dimensional cell surface meshes (VTK `.vtu`, one label per cell) used by all geometric analyses. |
| `shared/lineage/` | Cell lineage trees (which cells derive from which division). |
| `shared/code/` | Helper modules imported by several figure scripts. |
| `SupplementaryVideos/` | Code and input files for Supporting Information Videos S1–S5 (see below). |
| `MANIFEST.csv` | Every file with its size and MD5 checksum. |

### Meshes (`shared/meshes/`)

| Folder | Specimens | Notes |
|---|---|---|
| `marchantia_2cell` | 30 (29 used in the figures) | Embryos aligned so that the body axis is Z; whole-embryo mesh plus per-cell-group meshes (`<cells>__mgx.vtu`) |
| `marchantia_4cell` | 24 | as above |
| `marchantia_8cell` | 18 | as above |
| `marchantia_16cell` | 10 | Embryos used for the fourth-division analyses (Figs 3e, 5, 6, S5) |
| `arabidopsis_2cell`, `_4cell`, `_8cell`, `_16cell` | 16, 9, 8, 8 | Reconstructed from the public Arabidopsis collection (Laruelle et al., 2022; https://doi.org/10.15454/HIIBKW) with the same pipeline |

The mesh used for the "1 inner cell" section in Fig. 5a (embryo 250711_1-5, a re-segmentation) is in `Fig5/data/5a_sections/Mp_16cell_250711_1-5_R16.vtu`.

## Figure index

| Figure | Data | Code |
|---|---|---|
| 1f Cavity and embryo axes | `Fig1/data/1f_cavity_embryo_axis_overlay` (cropped image stacks, calibration) | `preprocess_for_R.py` → `plot_axis_overlay.R` (`regenerate.ps1` runs both) |
| 1g Cavity–embryo axis angle | `cavity_vs_embryo_axis_angle_um_recheck.csv` (column `angle_um_deg`; `cavity_vs_embryo_axis_angle_all.csv` is the earlier pixel-based version) | `plot_cavity_embryo_axis_angle.R` |
| 2c, 2d End-cap radius | `endcap_radius_longaxis_per_embryo.csv` | `compute_endcap_radius.py` (from meshes) → `plot_endcap_radius_final.R` |
| 2e, 2f Volume asymmetry | `division1_cell_level_table.csv`, `division2_cell_level_pairs.csv`, `division3_cell_level_pairs.csv` | `plot_volume_violin.R` |
| 3b First division vs long axis | `Fig_angle_histogram_data_raw_2cell_G1.csv` (Marchantia), `apical2_preliminary_angles.csv` (Arabidopsis) | `violin_compare_prepare.py`, `violin_restyle.py` |
| 3c Second vs first division | `second_division_angles_by_sample.csv`, `arabidopsis_apical_pairwise_angles_by_event.csv` | `plot_second_division_angle_distribution.R` |
| 3d Third vs first and second divisions | `realwall_pairwise_angles_by_event.csv`, `arabidopsis_8cell_third_division_angles_by_event.csv` | `realwall_all.py` → `plot_third_scatter_with_arabidopsis.R`; Arabidopsis lineages in `3d_arabidopsis_8cell` |
| 3e Fourth division vs outer surface | `species_comparison_events.csv` | `00_…` to `10_…` (measurement) → `09_plot_violin.R` |
| 4a, 4b Plane distance and curvature | `fig4_wall_metrics_recomputed.csv` (values before recomputation, the "old" input of `compare_fig4_before_after.py` and `fig4_bc_curves.py`: `fig4ab_wall_metrics_before_recompute.csv`) | `recompute_fig4_metrics.py` → `fig4_bc_curves.py`, `fig4_bc_medians.py` |
| 4c Angle definitions (schematic) | none | `4c_schematic/fig4c_4cell.py` |
| 4d Δθ and Δφ | `division_plane_data_long.csv` (angle columns only), `simulation_workbooks/*.xlsx` | `plot_fig4.py`, `plot_fig4d_icons_v4_tilted.py` |
| 4e Area rank at matched α | `4ef_simulation/fig4d_equal_angle_percentile/fig4d_data.xlsx` | `plot_fig4.py`, final version `final_n29/fig4e_n29.py` (n = 29) |
| 4f Area difference and β fit | `4ef_simulation/fig4e_area_difference_beta/fig4e_data.xlsx` | `make_fig4e_data.py`, final version `final_n29/fig4f_n29.py` (n = 29) |
| 5a Longitudinal sections | `section_*.json`, `polys_R16_rot90.json` | `sections.py`, `plot_fig5.py`; "1 inner cell" panel: `5a_sections/sec_any.py` |
| 5b, 5c Curvature and distance | `fig5_wall_metrics_16cell.csv` | `compute_16cell_metrics.py`, `wall_metrics.py` → `plot_fig5.py` |
| 5d Radial displacement | `5d_events/events.csv` | `5d_events/measure.py` → `plot_fig5.py` |
| 5e Inward depth of the mother cell | `5e_mother_cell_shape/all_79_events.csv` (generation-4 events, n = 78) | `extract_features.py` → `plot_fig5.py` |
| 6b, 6c Δθ and Δφ to the minimum-area plane | `fig5_scan_16cell.csv`, `arabidopsis_upper_tier_events/primary_events.csv` | `scan_16cell.py` → `plot_fig6.py` (the `percentile_*` columns, the area percentile among all orientations, belong to a panel removed from the final figure and are kept for reference) |
| 7 Model | none (schematic) | `plot_fig8_*.py`, `fig7_*.py` (drawing helpers) |
| S1 Live vs fixed embryos | `live_vs_fixed_midsection.csv`, `live_vs_fixed_outlines.npy`, `size_live_fixed.csv` | `midsection_all.py`, `size_live_fixed.py` → `plot_figS1_v5.py` |
| S2 End-cap radius galleries | `vals_2cell/4cell/8cell.json` | `compute_endcap_radius.py` → `gallery_vertical.py` |
| S3 Epibasal vs hypobasal second division | `epi_hypo_second_plane_angles_by_sample.csv` | `plot_FigS4a.R` (a), `plot_FigS4b.py` (b) |
| S4 Areas of planes through the centroid | `real_2cell_area_curves.npy`, `landscape_full_maps.npy`, `basins_full.csv`, … | `axial_profiles.py`, `landscape_full.py`, `basins_full.py` → `plot_figS3_v4.py` |
| S5 Mother-cell shape | `Fig5/data/5e_mother_cell_shape/all_79_events.csv`, `FigS_shape_statistics.csv` | `plot_figS_shape.py`, `shape_icons.py` |
| S6 Cellular Potts model simulations | `cpm_area_distance_angle_16cell.csv` (columns described in `FigS6/data/README.md`) | `plot_figS6_cpm.py` |

## Supporting Information videos

The five videos were rendered from the cell surface meshes with PyVista (`SupplementaryVideos/code/si_movies.py`, which imports `render_clips.py` and `meshlib.py`). The camera is orthographic, so the 10 µm scale bar in each video is exact. No text is drawn on the frames.

| Video | Content | Input | Settings |
|---|---|---|---|
| S1 | First division in six 2-cell embryos, ordered from a near-transverse to a steeply tilted wall | `data/2cell_registered/` (axis-corrected meshes) | The registered meshes are not in micrometres; each embryo is rescaled by (V_raw / V_registered)^(1/3) using the raw MorphoGraphX mesh of the same embryo in `data/2cell_raw_um/` (factors in `data/render_logs/Video_S1_gallery2.json`) |
| S2 | 16-cell embryo 251203_f15 with four inner cells; outer cells fade | `shared/meshes/marchantia_16cell/Mp_Embryo_16cell_251203_f15_A1` | Inner cells: cells with more than 93% of their surface within 1.2 µm of another cell |
| S3 | 16-cell embryo 251203_f27 without inner cells | `shared/meshes/marchantia_16cell/Mp_Embryo_16cell_251203_f27_A1` | as Video S2 |
| S4 | Flat mother cell (embryo 251203_f17, cells 31 and 33; inward depth 1.07, no inner cell) | `shared/meshes/marchantia_16cell/Mp_Embryo_16cell_251203_f17_A1` | Pink, minimum-area plane through the mother-cell centroid; white, observed new wall |
| S5 | Pointed mother cell (embryo 250711_3-5, cells 8 and 3; inward depth 2.17, inner cell formed) | `shared/meshes/marchantia_16cell/Mp_Embryo_16cell_250711_3-5_A1` | as Video S4 |

Inward depths are from `Fig5/data/5e_mother_cell_shape/all_79_events.csv`. The 16-cell meshes are identical to those in `shared/meshes/`; the lineage files read by the code are in `data/16cell_lineage/`. `meshlib.py` sets the data root (`ROOT`) to the authors' disk; point it to this package to run the code. `data/render_logs/` records, for each video, the cells shown, the crop, and the pixels per micrometre.

Several script names follow an earlier figure numbering (for example `plot_FigS4a.R` draws the current Fig. S3a, `plot_figS3_v4.py` the current Fig. S4, and `plot_fig8_*.py` the current Fig. 7). Where several versions of a script are present, the one named in the table is the version used for the published figure.

## Running the code

- Python 3.13 with numpy 2.4, pandas 3.0, scipy 1.17, matplotlib 3.10, pyvista 0.47, python-pptx 1.0, openpyxl 3.1.
- R 4.5.2 with readr, dplyr, tidyr, ggplot2 and svglite.
- R scripts read their input from the working directory: run them from the folder that contains the CSV.
- Most Python scripts contain absolute paths from the authors' computer (shown as `<local>/` followed by the original file or folder name, for example `<local>/events.csv`). Point these to the corresponding file in this package; the file names are unchanged.
- `Fig6/code/plot_fig6.py` reads its inputs with paths relative to this package and runs as is from its own folder.
- `FigS6/code/plot_figS6_cpm.py` reads its input with a path relative to this package and runs as is; it writes the figure into the current folder.
- Some plotting scripts write directly into the PowerPoint files used to assemble the figures; those files are not part of this package. Final layout, labels and icons were assembled in PowerPoint.

## Not included

- The Cellular Potts model simulation code and the simulated voxel states (Fig. S6); the package contains the measurements taken from the final states.
- Raw confocal image stacks (Nikon `.nd2`) and segmented label volumes (about 11 GB); available from the corresponding author on request.
- The Fiji plugin for body-axis alignment and coordinate standardization: https://github.com/wangyuer1-lang/Mp_embryo_axis_tools_fiji
- The original Arabidopsis image stacks: Data INRAE, https://doi.org/10.15454/HIIBKW
- Photographs and microscopy panels (Figs 1a–e, 2a) and hand-drawn schematics (Figs 2b, 3a, 6a).

## License

The code in this repository is released under the MIT License (see `LICENSE`). The data (tables, meshes, lineage files and render logs) are released under the Creative Commons Attribution 4.0 International License (CC BY 4.0, https://creativecommons.org/licenses/by/4.0/). Please cite the article when using them.

## Contact

Please contact the corresponding authors of the article.
