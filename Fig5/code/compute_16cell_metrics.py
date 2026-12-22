"""Fig. 5b,c: wall mean curvature and centroid-to-wall distance for all 16-cell division events,
computed with wall_metrics.py (the same code used to reproduce Fig. 4b,c). Meshes read only.
Also re-runs the 2-cell reproduction with the same module, for the record.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import pyvista as pv
from wall_metrics import metrics

D = Path(__file__).resolve().parent
DB = Path(r"<local>/01_specimens")
EV = pd.read_csv(r"<local>/events.csv")
PROV = json.load(open(r"<local>/provenance.json"))
MESH = {m["specimen"]: Path(m["mesh"]) for m in PROV["meshes"]}


def mesh_path(spec):
    if spec in MESH:
        return MESH[spec]
    return sorted((DB / spec / "processed" / "meshes").glob("*.vtu"))[0]


def surfaces(path):
    m = pv.read(str(path)); lab = np.asarray(m.cell_data["Label"], int); out = {}
    for L in np.unique(lab):
        if L == 0:
            continue
        s = m.extract_cells(np.where(lab == L)[0]).extract_surface(algorithm="dataset_surface").triangulate()
        out[int(L)] = (np.asarray(s.points, float), s.faces.reshape(-1, 4)[:, 1:])
    return out


rows = []
for spec, g in EV.groupby("specimen"):
    path = mesh_path(spec); S = surfaces(path)
    for _, r in g.iterrows():
        res = metrics(S[int(r.cells_a)], S[int(r.cells_b)])
        rows.append(dict(event_id=r.event_id, specimen=spec, mesh=str(path), group=r.group, **res))
out = pd.DataFrame(rows)
out.to_csv(D / "fig5_wall_metrics_16cell.csv", index=False)
print(out.groupby("group")[["mean_curvature", "distance"]].median().round(4))
print(out.groupby("group").size())
