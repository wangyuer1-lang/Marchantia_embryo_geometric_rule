"""Recompute Fig. 4b,c (2-cell; 4-cell epibasal / hypobasal) with wall_metrics.py, the code used for Fig. 5b,c.
Events: revise/test2/plane_centroid_offset_all.csv (same 29 + 48 walls as Fig. 4).
4-cell domains: fig3_epi_hypo_second_plane_angle_analysis (top parent = hypobasal, as in Figs 1-3).
Meshes read only. Output: fig4_wall_metrics_recomputed.csv
"""
from pathlib import Path
import re
import pandas as pd
import pyvista as pv
import numpy as np
from wall_metrics import metrics

D = Path(__file__).resolve().parent
ROOT = Path(r"<local>/MGX_VTU")
REV = Path(r"<local>/revise")


def load(f):
    s = pv.read(str(f)).extract_surface(algorithm="dataset_surface").triangulate()
    return np.asarray(s.points, float), s.faces.reshape(-1, 4)[:, 1:]


ev = pd.read_csv(REV / "test2/plane_centroid_offset_all.csv")
ev = ev[ev.stage.isin(["2cell", "4cell"])]
side = pd.read_csv(REV / "fig3_epi_hypo_second_plane_angle_analysis/epi_hypo_second_plane_angles_by_sample.csv")
dom = {}
for _, r in side.iterrows():
    emb = r.sample_id.split("__", 1)[1]
    top = re.search(r"top parent=(\d+)", str(r.notes)); bot = re.search(r"bottom parent=(\d+)", str(r.notes))
    if top: dom[(emb, int(top.group(1)))] = "4-cell hypobasal"
    if bot: dom[(emb, int(bot.group(1)))] = "4-cell epibasal"

rows = []
for _, r in ev.iterrows():
    d = ROOT / r.stage / r.embryo
    m = metrics(load(d / f"{int(r.child_a)}__mgx.vtu"), load(d / f"{int(r.child_b)}__mgx.vtu"))
    group = "2-cell" if r.stage == "2cell" else dom.get((r.embryo, int(r.parent)), "unassigned")
    rows.append(dict(embryo=r.embryo, stage=r.stage, parent=int(r.parent), group=group, **m))
out = pd.DataFrame(rows)
out.to_csv(D / "fig4_wall_metrics_recomputed.csv", index=False)
print(out.groupby("group").size())
print(out.groupby("group")[["mean_curvature", "distance"]].median().round(4))
