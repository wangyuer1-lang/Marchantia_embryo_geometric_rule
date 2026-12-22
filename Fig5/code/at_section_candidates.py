"""Candidate longitudinal sections for the Arabidopsis 16-cell embryo in Fig. 5a (read-only meshes).

For every Arabidopsis 16-cell specimen in events.csv: body axis = lower-tier -> upper-tier centroid (apical up);
section planes contain the axis, rotated 0-165 deg in 15 deg steps, through the embryo centre.
Fragmentation score (lower = cleaner): pieces beyond one per cell + 20 x gap fraction
(gap = 1 - summed cell area / area of the outline polygon union approximated by the convex hull).
Inner cells must be cut (>= 4 inner cells visible). Writes cand_<spec>_<angle>.json and at_candidates.csv.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import pyvista as pv
from scipy.spatial import ConvexHull
from sections import cells_of, centroid, loops

D = Path(__file__).resolve().parent
DB = Path(r"<local>/01_specimens")
EV = pd.read_csv(r"<local>/events.csv")


def parea(p):
    p = np.asarray(p); return 0.5 * abs(np.dot(p[:, 0], np.roll(p[:, 1], -1)) - np.dot(p[:, 1], np.roll(p[:, 0], -1)))


rows = []
for spec, e in EV[EV.species == "Arabidopsis"].groupby("specimen"):
    path = sorted((DB / spec / "processed" / "meshes").glob("*.vtu"))[0]
    cells = cells_of(pv.read(str(path)))
    inner = set(e.loc[e.daughter_a_inner, "cells_a"].astype(int)) | set(e.loc[e.daughter_b_inner, "cells_b"].astype(int))
    up = set(e.loc[e.group == "AT_upper", ["cells_a", "cells_b"]].values.ravel().astype(int))
    lo = set(e.loc[e.group == "AT_lower", ["cells_a", "cells_b"]].values.ravel().astype(int))
    if not up or not lo:
        continue
    cu = np.mean([centroid(cells[c]) for c in up if c in cells], 0); cl = np.mean([centroid(cells[c]) for c in lo if c in cells], 0)
    axis = (cu - cl) / np.linalg.norm(cu - cl)
    ec = np.mean([centroid(s) for s in cells.values()], 0)
    tmp = np.array([1.0, 0, 0]) if abs(axis[0]) < 0.9 else np.array([0, 1.0, 0])
    u0 = np.cross(axis, tmp); u0 /= np.linalg.norm(u0); v0 = np.cross(axis, u0)
    for deg in range(0, 180, 15):
        t = np.deg2rad(deg); n = np.cos(t) * u0 + np.sin(t) * v0; ex = np.cross(n, axis)
        polys, pieces, total, ncell, ninner = {}, 0, 0.0, 0, 0
        for c, s in cells.items():
            sl = s.slice(normal=n, origin=ec)
            if not sl.n_points:
                continue
            ps = [np.c_[(lp - ec) @ ex, (lp - ec) @ axis] for lp in loops(sl)]
            ps = [p for p in ps if len(p) > 3]
            if not ps:
                continue
            big = max(parea(p) for p in ps)
            keep = [p for p in ps if parea(p) > 0.02 * big]
            pieces += len(keep) - 1; total += sum(parea(p) for p in keep); ncell += 1; ninner += c in inner
            polys[c] = [p.tolist() for p in keep]
        if ncell < 6:
            continue
        pts = np.vstack([np.asarray(p) for ps in polys.values() for p in ps])
        gap = 1 - total / ConvexHull(pts).volume
        score = pieces + 20 * gap
        key = f"{spec.replace('At_Embryo_16cell_', '')}_{deg:03d}"
        json.dump({"key": key, "inner": sorted(int(c) for c in inner), "polys": {str(k): v for k, v in polys.items()},
                   "note": f"apical up; rotation {deg} deg"}, open(D / f"cand_{key}.json", "w"))
        rows.append(dict(key=key, specimen=spec, angle=deg, cells=ncell, inner_cut=ninner, pieces=pieces, gap=round(gap, 3), score=round(score, 2)))
df = pd.DataFrame(rows)
df = df[df.inner_cut >= 4].sort_values("score")
df.to_csv(D / "at_candidates.csv", index=False)
print(df.head(12).to_string(index=False))
