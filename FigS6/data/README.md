# Fig. S6: Cellular Potts model simulations at the 16-cell stage

`cpm_area_distance_angle_16cell.csv` lists the final states of the Cellular Potts model simulations (Methods S1.11) for the 85 fourth-division mother cells shown in Fig. S6: 56 Marchantia divisions that did not form inner cells (`MP_no`), 15 that formed inner cells (`MP_inner`) and 14 divisions in the upper tier of Arabidopsis (`AT_upper`). Each mother cell has 510 rows, one per simulation, except `16_cell_251203_f21_A1_cleaned_230`, whose state 32 has no angle measurement and was removed (43 349 rows in total).

The simulations and the measurements in this table were made by A. Osada. The simulation code and the simulated voxel states are not part of this package.

`FigS6/code/plot_figS6_cpm.py` draws Fig. S6 from this table. Run without arguments, it reads this file and writes `FigS6_cpm.png`, `FigS6_cpm.pdf` and `FigS6_cpm_data.csv` into the current folder.

## Definitions

- R: radius of a sphere with the same volume as the mother cell. All distances are divided by R.
- Boundary points: midpoints of pairs of 6-connected voxels belonging to the two daughter cells.
- Plane center: mean of the boundary points. For a curved plane it lies off the plane.
- Mother-cell centroid: mean coordinate of the voxels of the two daughter cells.
- Before measurement, the label images of the actual divisions were padded with three voxels and closed morphologically for each label; the simulated final states received the same closing.

## Columns

Identifiers

| Column | Description |
|---|---|
| `name` | Mother-cell name used in the simulation output |
| `individual` | Short form of `name` |
| `group` | Group label used in the simulation output (At, Mp, type1, type2) |
| `wang_event_id` | Division event identifier, matching `event_id` in `Fig6/data/fig5_scan_16cell.csv` |
| `wang_group` | Group in Figs 6 and S6: `MP_no`, `MP_inner` or `AT_upper` |
| `number` | Simulation number within the mother cell (1–510) |

Initial orientation (derived from `number`)

| Column | Description |
|---|---|
| `init_theta_deg` | Polar angle θ of the initial plane normal (18, 36, 54, 72 or 90°) |
| `init_phi_deg` | Azimuthal angle φ of the initial plane normal (0–338.8°, steps of 21.2°) |
| `init_label_swap` | Side of the initial plane assigned to the larger daughter cell (0 or 1) |
| `init_repeat` | Repeat number for the same initial condition (0–2) |

The normal is (sin θ cos φ, sin θ sin φ, cos θ), with axes in the order of the voxel array.

Values for each simulated plane

| Column | Description |
|---|---|
| `area_over_real` | Area of the simulated plane divided by the area of the actual division plane; mean of 100 measurements |
| `area_rank` | Rank of `area_over_real` within the mother cell (1 = smallest) |
| `is_min_area` | True for the state with the smallest area in the mother cell |
| `angle_to_real_deg` | Angle between the normals of the simulated and the actual division plane, folded to 0–90°; mean of 100 measurements. x axis of Fig. S6 |
| `dist_min_from_real_center_over_R` | Shortest distance from the actual division-plane center to the simulated plane / R; from the final state. y axis of Fig. S6 |
| `dist_center_to_real_center_over_R` | Distance between the centers of the simulated and the actual division plane / R |
| `dist_min_from_mother_centroid_over_R` | Shortest distance from the mother-cell centroid to the simulated plane / R |
| `dist_center_to_mother_centroid_over_R` | Distance from the mother-cell centroid to the center of the simulated plane / R |
| `is_match` | True when `angle_to_real_deg` < 15 and `dist_min_from_real_center_over_R` < 0.15 (not used in Fig. S6) |

Values for each mother cell (repeated on every row of that cell)

| Column | Description |
|---|---|
| `mother_R_vox` | R in voxels |
| `real_area_vox2` | Area of the actual division plane in voxel-face units, computed with the Crofton formula |
| `real_center_to_real_surface_over_R` | Shortest distance from the actual division-plane center to the actual division plane itself / R; non-zero when the plane is curved. Black triangles in Fig. S6 |
| `real_dist_min_from_mother_centroid_over_R` | Shortest distance from the mother-cell centroid to the actual division plane / R |
| `real_center_to_mother_centroid_over_R` | Distance from the mother-cell centroid to the actual division-plane center / R |

## Notes

- Area and angle are means of 100 measurements (every 10 steps from step 2000 to 3000); distances are from the final state.
- Simulated areas are about 3–4% larger than the actual plane area even for states with nearly the same orientation, probably because the simulated boundary is roughened by fluctuations at finite temperature.
- One voxel corresponds to about 0.03 R (median R, 30.6 voxels; range 21.7–38.3).
- Fig. S6 colors each point by the area percentile within its mother cell: rank of `area_over_real` (average rank for ties), (rank − 1) / (n − 1) × 100.
