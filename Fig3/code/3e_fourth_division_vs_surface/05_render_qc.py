"""3D renders so the numbers can be checked by eye.

Per embryo: the outer surface as a translucent shell with every last-division
wall drawn inside it, coloured by orientation class, from four viewpoints around
the body axis; plus the daughters the analysis calls buried, so it is visible
whether a genuine inner cell was produced.

Also one methods figure: for a representative periclinal and a representative
anticlinal division, the wall, the local epidermal patch used for the surface
direction, and the two normals whose angle is reported.
"""
from pathlib import Path
import importlib.util
import json
import numpy as np
import pandas as pd
import pyvista as pv

pv.OFF_SCREEN = True
OUT = Path(__file__).resolve().parent
QC = OUT / "qc_renders"
QC.mkdir(exist_ok=True)

spec = importlib.util.spec_from_file_location("meas", OUT / "02_measure_angles.py")
meas = importlib.util.module_from_spec(spec)
spec.loader.exec_module(meas)

C_PERI, C_OBL, C_ANTI = "#56B4E9", "#999999", "#D55E00"
CLS_COLOR = {"periclinal": C_PERI, "oblique": C_OBL, "anticlinal": C_ANTI}

last = pd.read_csv(OUT / "division_plane_vs_epidermis_last_division.csv")


def submesh(emb, mask):
    """A pyvista surface built from a boolean triangle mask."""
    idx = np.where(mask)[0]
    tri = emb.tri[idx]
    keep, inv = np.unique(tri, return_inverse=True)
    faces = np.column_stack(
        [np.full(len(tri), 3), inv.reshape(-1, 3)]).ravel()
    return pv.PolyData(emb.points[keep], faces)


def wall_mask(emb, a, b):
    return np.isin(emb.lab, [a]) & np.isin(emb.partner, [b])


for f in sorted((OUT / "lineage").glob("At_*.json")):
    rec = json.loads(f.read_text())
    short = rec["specimen"].replace("At_Embryo_16cell_", "")
    emb = meas.Embryo(rec["mesh"], exclude=rec["excluded_labels"])
    g = last[last.specimen == rec["specimen"]]
    shell = submesh(emb, emb.exterior)

    # ---- walls, four views -------------------------------------------
    pl = pv.Plotter(shape=(1, 4), window_size=(2000, 560), off_screen=True)
    for k, azim in enumerate([0, 90, 180, 270]):
        pl.subplot(0, k)
        pl.add_mesh(shell, color="#d9d9d9", opacity=0.22, specular=0.1)
        for _, r in g.iterrows():
            a = int(r.cells_a)
            b = int(r.cells_b)
            m = wall_mask(emb, a, b) | wall_mask(emb, b, a)
            if not m.any():
                continue
            pl.add_mesh(submesh(emb, m), color=CLS_COLOR[r.orientation],
                        opacity=1.0, specular=0.2)
        pl.camera_position = "yz"
        pl.camera.azimuth = azim
        pl.reset_camera()
        pl.add_text(f"{azim} deg", font_size=9, color="black")
    pl.set_background("white")
    pl.screenshot(str(QC / f"{short}_walls.png"))
    pl.close()

    # ---- buried daughters --------------------------------------------
    buried = []
    for _, r in g.iterrows():
        for cell, frac in ((int(r.cells_a), r.exterior_frac_a),
                           (int(r.cells_b), r.exterior_frac_b)):
            if frac < 0.05:
                buried.append(cell)
    pl = pv.Plotter(shape=(1, 2), window_size=(1000, 560), off_screen=True)
    for k, azim in enumerate([0, 180]):
        pl.subplot(0, k)
        pl.add_mesh(shell, color="#d9d9d9", opacity=0.15)
        for c in buried:
            pl.add_mesh(submesh(emb, emb.lab == c), color="#56B4E9",
                        opacity=1.0)
        pl.camera_position = "yz"
        pl.camera.azimuth = azim
        pl.reset_camera()
    pl.set_background("white")
    pl.add_text(f"{short}: {len(buried)} buried daughter cell(s)",
                font_size=10, color="black")
    pl.screenshot(str(QC / f"{short}_buried_cells.png"))
    pl.close()
    print("rendered", short, f"({len(g)} walls, {len(buried)} buried)")

# ---------------------------------------------------------------------
#  Methods figure: what is actually being measured
# ---------------------------------------------------------------------
examples = [
    last.loc[last.angle_deg.idxmin()],            # clearest periclinal
    last.loc[last.angle_deg.idxmax()],            # clearest anticlinal
]
pl = pv.Plotter(shape=(1, 2), window_size=(1400, 700), off_screen=True)
for k, r in enumerate(examples):
    rec = json.loads((OUT / "lineage" /
                      f"{r.specimen}.json").read_text())
    emb = meas.Embryo(rec["mesh"], exclude=rec["excluded_labels"])
    a, b = int(r.cells_a), int(r.cells_b)
    mother = [a, b]
    w = emb.wall_from_points([a], [b])
    vol = sum(emb.vol[c] for c in mother)
    r_m = (3.0 * vol / (4.0 * np.pi)) ** (1.0 / 3.0)
    s = emb.surface_normal(mother, wall=w["points"], radius=r_m)

    from scipy.spatial import cKDTree
    dwall, _ = cKDTree(w["points"]).query(emb.cen, k=1)
    sel_surf = np.isin(emb.lab, mother) & emb.exterior & (dwall < r_m)
    if emb.area[sel_surf].sum() <= 0.10 * emb.area[
            np.isin(emb.lab, mother) & emb.exterior].sum():
        sel_surf = np.isin(emb.lab, mother) & emb.exterior

    pl.subplot(0, k)
    pl.add_mesh(submesh(emb, np.isin(emb.lab, mother)),
                color="#f0f0f0", opacity=0.18)
    pl.add_mesh(submesh(emb, sel_surf), color="#009E73", opacity=0.45)
    pl.add_mesh(submesh(emb, wall_mask(emb, a, b) | wall_mask(emb, b, a)),
                color="#D55E00" if r.angle_deg > 45 else "#56B4E9",
                opacity=1.0)
    L = 1.4 * r_m
    pl.add_mesh(pv.Arrow(start=w["centre"], direction=w["normal"],
                         scale=L), color="black")
    pl.add_mesh(pv.Arrow(start=s["centre"], direction=s["normal"],
                         scale=L), color="#009E73")
    # Look along the common perpendicular of the two normals, so the measured
    # angle is the angle actually seen between the two arrows.
    view = np.cross(w["normal"], s["normal"])
    if np.linalg.norm(view) < 1e-6:
        view = np.array([1.0, 0.0, 0.0])
    view /= np.linalg.norm(view)
    ctr = 0.5 * (w["centre"] + s["centre"])
    pl.camera_position = [tuple(ctr + 6 * r_m * view), tuple(ctr),
                          tuple(meas.unit(w["normal"]))]
    pl.reset_camera()
    pl.add_text(f"{r.short}  cells {a} and {b}\n"
                f"angle = {r.angle_deg:.1f} deg  ({r.orientation})\n"
                f"black = division-plane normal\n"
                f"green = epidermal patch + its normal",
                font_size=10, color="black")
pl.set_background("white")
pl.screenshot(str(QC / "_methods_example.png"))
pl.close()
print("\nrenders in", QC)
