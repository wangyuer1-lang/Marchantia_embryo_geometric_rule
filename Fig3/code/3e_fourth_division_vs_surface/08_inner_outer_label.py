"""Label each daughter cell inner or outer, from the mesh only.

This is a measured property of the cell and does not depend on any angle.

Criterion: a cell is INNER if less than 10 % of its surface is free, that is,
if it is enclosed by other cells. A cell sitting on the outside of the embryo
keeps 13 to 58 % of its surface free in these two series, so the two groups are
well separated in every embryo.

One detail matters. The contact test here uses a wider tolerance than the angle
measurement does (2.0 triangle spacings instead of 1.2). The angle needs a
tight test so that no wall triangle is mistaken for free surface. The
inner/outer call needs a loose one, because a small gap between neighbouring
cells otherwise reads as free surface: At_Embryo_16cell_Col0_654, whose label
volume carries a one-voxel watershed line between every pair of cells, gave its
enclosed cells 0.100 to 0.223 at the tight threshold, against 0.003 to 0.103 in
its sibling Col0_570. At 2.0 it falls in line (0.012 to 0.099) with no effect on
any other embryo. The angle pipeline is left untouched at 1.2.

Writes `inner_outer_by_cell.csv` and adds the daughter labels to
`species_comparison_events.csv`.
"""
from pathlib import Path
import importlib.util
import json
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
MP = OUT.parent / "division_plane_vs_epidermis_16cell"
CONTACT_FOR_LAYER = 2.0
INNER_MAX_FREE = 0.10

sp = importlib.util.spec_from_file_location("meas", OUT / "02_measure_angles.py")
meas = importlib.util.module_from_spec(sp)
sp.loader.exec_module(meas)
meas.CONTACT_TRI = CONTACT_FOR_LAYER

cells = []
for folder, species in [(OUT, "Arabidopsis"), (MP, "Marchantia")]:
    for f in sorted((folder / "lineage").glob("*_Embryo_16cell_*.json")):
        rec = json.loads(f.read_text())
        emb = meas.Embryo(rec["mesh"], exclude=rec["excluded_labels"])
        for lab in emb.labels:
            frac = emb.exterior_area([lab]) / emb.total_area([lab])
            cells.append(dict(species=species, specimen=rec["specimen"],
                              label=lab,
                              free_surface_fraction=round(float(frac), 4),
                              is_inner=bool(frac < INNER_MAX_FREE)))

cel = pd.DataFrame(cells)
cel.to_csv(OUT / "inner_outer_by_cell.csv", index=False)

print(f"inner = free surface fraction < {INNER_MAX_FREE} "
      f"(contact tolerance {CONTACT_FOR_LAYER} triangle spacings)\n")
print("per embryo: how many of the 16 cells are inner, and how close the call is")
for species, g in cel.groupby("species"):
    print(f"  {species}")
    for spec, gg in g.groupby("specimen"):
        v = np.sort(gg.free_surface_fraction.values)
        n = int(gg.is_inner.sum())
        below = v[v < INNER_MAX_FREE]
        above = v[v >= INNER_MAX_FREE]
        margin = (f"{above.min() - below.max():.3f}" if len(below) and len(above)
                  else "n/a")
        print(f"    {spec.split('16cell_')[1]:<16} inner={n:>2}   "
              f"highest inner={below.max():.3f} " if len(below) else
              f"    {spec.split('16cell_')[1]:<16} inner={n:>2}   "
              f"highest inner=   -   ", end="")
        print(f"lowest outer={above.min():.3f}  gap={margin}"
              if len(above) else "all cells inner")

inner = {(r.specimen, int(r.label)): bool(r.is_inner) for r in cel.itertuples()}
ev = pd.read_csv(OUT / "species_comparison_events.csv")


def side_is_inner(row, col):
    labs = [int(x) for x in str(row[col]).split("+")]
    return all(inner.get((row["specimen"], l), False) for l in labs)


ev["daughter_a_inner"] = ev.apply(lambda r: side_is_inner(r, "cells_a"), axis=1)
ev["daughter_b_inner"] = ev.apply(lambda r: side_is_inner(r, "cells_b"), axis=1)
ev["n_inner_daughters"] = (ev.daughter_a_inner.astype(int)
                           + ev.daughter_b_inner.astype(int))
ev["outcome"] = np.where(ev.n_inner_daughters > 0,
                         "inner cell formed", "no inner cell")
ev.to_csv(OUT / "species_comparison_events.csv", index=False)

print("\ndivision events by outcome")
print(ev.groupby(["species", "outcome"]).size().to_string())
if (ev.n_inner_daughters == 2).any():
    print("NOTE: divisions that put BOTH daughters inside:",
          int((ev.n_inner_daughters == 2).sum()))
print("\nangle by outcome")
print(ev.groupby(["species", "outcome"]).angle_deg
      .describe()[["count", "min", "50%", "max"]].round(1).to_string())
print("\nwrote", OUT / "inner_outer_by_cell.csv")
