"""Fig. 5a: longitudinal sections of 16-cell embryos, body axis vertical.

Body axis
  Marchantia: line between the centroids of the two first-division domains (lineage tree root children);
              the hypobasal domain is put on top (as in Figs 1-3). It is identified as the domain whose
              terminal pole is rounder (larger end-cap radius, as in Fig. 2c).
  Arabidopsis: from the lower-tier to the upper-tier centroid (tiers from events.csv), apical on top.
Section plane: contains the body axis; rotated about it (and shifted) to cut the inner cells widest.
Inner cells: as curated in events.csv. Output: section_<key>.json with 2-D polygons per cell.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import pyvista as pv

DB = Path(r"<local>/01_specimens")
LIN = Path(r"<local>/lineage")
EV = pd.read_csv(r"<local>/events.csv")
OUT = Path(__file__).resolve().parent
SPEC = {
    "At_570": ("At_Embryo_16cell_Col0_570", DB / "At_Embryo_16cell_Col0_570/processed/meshes/16c_Col0_570.vtu"),
    "Mp_f21": ("Mp_Embryo_16cell_251203_f21_A1", DB / "Mp_Embryo_16cell_251203_f21_A1/processed/meshes/16 cell_251203_f21_A1_cleaned.vtu"),
    "Mp_f17": ("Mp_Embryo_16cell_251203_f17_A1", DB / "Mp_Embryo_16cell_251203_f17_A1/processed/meshes/16 cell_251203_f17_A1.vtu"),
    "Mp_f15": ("Mp_Embryo_16cell_251203_f15_A1", DB / "Mp_Embryo_16cell_251203_f15_A1/processed/meshes/16 cell_251203_f15_A1.vtu"),
}


def cells_of(m):
    lab = np.asarray(m.cell_data["Label"], int)
    out = {}
    for L in np.unique(lab):
        if L == 0:
            continue
        out[int(L)] = m.extract_cells(np.where(lab == L)[0]).extract_surface(algorithm="dataset_surface").triangulate()
    return out


def centroid(s):
    return np.asarray(s.points).mean(0)


def endcap_radius(pts, axis, end):
    t = pts @ axis
    lo, hi = t.min(), t.max()
    sel = t > hi - 0.1 * (hi - lo) if end > 0 else t < lo + 0.1 * (hi - lo)
    p = pts[sel] - np.outer(pts[sel] @ axis, axis)
    c = p.mean(0)
    return np.linalg.norm(p - c, axis=1).mean()


def loops(sl):
    """Closed 2-D loops from a slice polyline set."""
    st = sl.strip()
    res, i, L = [], 0, st.lines
    while i < len(L):
        n = L[i]; idx = L[i + 1:i + 1 + n]; i += n + 1
        if n >= 3:
            res.append(np.asarray(st.points)[idx])
    return res


def section(key):
    spec, path = SPEC[key]
    m = pv.read(str(path))
    cells = cells_of(m)
    allpts = np.asarray(m.points)
    e = EV[EV.specimen == spec]
    inner = set(e.loc[e.daughter_a_inner, "cells_a"].astype(int)) | set(e.loc[e.daughter_b_inner, "cells_b"].astype(int))
    if key.startswith("At"):
        up = set(e.loc[e.group == "AT_upper", ["cells_a", "cells_b"]].values.ravel().astype(int))
        lo = set(e.loc[e.group == "AT_lower", ["cells_a", "cells_b"]].values.ravel().astype(int))
        cu = np.mean([centroid(cells[c]) for c in up], 0); cl = np.mean([centroid(cells[c]) for c in lo], 0)
        axis = (cu - cl) / np.linalg.norm(cu - cl); note = "apical (upper tier) up"
    else:
        lin = json.loads((LIN / f"{spec}.json").read_text())
        depth = {int(k): v for k, v in lin["node_depth"].items()}
        root = [k for k, v in depth.items() if v == 0][0]
        a, b = lin["tree_map"][str(root)]
        A = lin["node_leaves"][str(a)]; B = lin["node_leaves"][str(b)]
        ca = np.mean([centroid(cells[c]) for c in A], 0); cb = np.mean([centroid(cells[c]) for c in B], 0)
        axis = (ca - cb) / np.linalg.norm(ca - cb)
        ra, rb = endcap_radius(allpts, axis, +1), endcap_radius(allpts, axis, -1)
        if rb > ra:  # put the rounder (hypobasal) pole on top
            axis = -axis
        note = f"hypobasal up; end-cap radii {max(ra, rb):.2f} vs {min(ra, rb):.2f}"
    ec = allpts.mean(0)
    tmp = np.array([1.0, 0, 0]) if abs(axis[0]) < 0.9 else np.array([0, 1.0, 0])
    u0 = np.cross(axis, tmp); u0 /= np.linalg.norm(u0); v0 = np.cross(axis, u0)
    target = [c for c in inner] if inner else list(cells)
    best = None
    for ang in np.deg2rad(np.arange(0, 180, 6)):
        n = np.cos(ang) * u0 + np.sin(ang) * v0
        if inner and not key.startswith("At"):
            org = ec + n * ((np.mean([centroid(cells[c]) for c in inner], 0) - ec) @ n)
        else:
            org = ec
        area = 0.0
        for c in target:
            sl = cells[c].slice(normal=n, origin=org)
            if sl.n_points:
                for lp in loops(sl):
                    q = np.c_[lp @ np.cross(n, axis), lp @ axis]
                    area += 0.5 * abs(np.dot(q[:-1, 0], q[1:, 1]) - np.dot(q[1:, 0], q[:-1, 1]))
        if best is None or area > best[0]:
            best = (area, n, org)
    _, n, org = best
    ex = np.cross(n, axis)
    polys = {}
    for c, s in cells.items():
        sl = s.slice(normal=n, origin=org)
        if sl.n_points:
            polys[c] = [np.c_[(lp - ec) @ ex, (lp - ec) @ axis].tolist() for lp in loops(sl)]
    json.dump({"key": key, "inner": sorted(int(c) for c in inner), "polys": polys, "note": note},
              open(OUT / f"section_{key}.json", "w"))
    return note, len(polys), sorted(inner)


if __name__ == "__main__":
    for k in SPEC:
        print(k, section(k))
