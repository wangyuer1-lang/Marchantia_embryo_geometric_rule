"""Rebuild the 8 Arabidopsis 8-cell lineages with the authors' lineage software (bidirectional build, as in the GUI), using Zones
and Forced Zone Pairs for the third-division sister pairs (upper cell | lower sister, true_W4_pairs.json).
Embryos whose first build is already correct (Col_005) get the same zones, so all 8 carry the evidence.
Checks after the rebuild: leaf pairs = true W4 pairs; the two halves each hold two columns that share a wall; W2 and
both W3 walls are vertical (normal > 60 deg from the W4 mean normal) and W2 vs W3 > 60 deg. Read-only on meshes."""
import sys, os, json
sys.path.insert(0, r"<local>/plant_cell_lineage_builder_v12")
import numpy as np, pandas as pd, pyvista as pv
from scipy.spatial import cKDTree
from lineage_builder.engine import build_tree_bidirectional

VAL = r"<local>/8 cell"
OUT = os.path.dirname(os.path.abspath(__file__))
sol = json.load(open(os.path.join(OUT, "true_W4_pairs.json")))
unit = lambda v: v / (np.linalg.norm(v) + 1e-12)
acute = lambda a, b: float(np.degrees(np.arccos(abs(float(np.clip(np.dot(unit(a), unit(b)), -1, 1))))))


def tri_geom(m):
    pts = np.asarray(m.points, float)
    try:
        tri = np.asarray(m.cell_connectivity).reshape(m.n_cells, 3)
    except Exception:
        tri = np.asarray(m.cells).reshape(m.n_cells, 4)[:, 1:]
    v0, v1, v2 = pts[tri[:, 0]], pts[tri[:, 1]], pts[tri[:, 2]]
    return (v0 + v1 + v2) / 3.0, 0.5 * np.linalg.norm(np.cross(v1 - v0, v2 - v0), axis=1)


def wall(cen, lab, A, B, h):
    iA = np.where(np.isin(lab, list(A)))[0]; iB = np.where(np.isin(lab, list(B)))[0]
    d, _ = cKDTree(cen[iB]).query(cen[iA], k=1)
    for eps in (0.25, 0.5, 1.0):
        w = cen[iA][d < eps * h]
        if len(w) >= 10:
            break
    X = w - w.mean(0)
    return unit(np.linalg.eigh(X.T @ X)[1][:, 0]), len(w)


def leaves(tm, n):
    return [n] if n not in tm else leaves(tm, tm[n][0]) + leaves(tm, tm[n][1])


rows, saved = [], {}
for name, s in sol.items():
    mp = os.path.join(VAL, name + ".vtu")
    upper = set(s["upper"])
    zones, names, fzp = [], [], []
    for k, (a, b) in enumerate(s["pairs"]):
        u, l = (a, b) if a in upper else (b, a)
        zones += [{u}, {l}]; names += [f"Zone {2 * k + 1}", f"Zone {2 * k + 2}"]; fzp.append((2 * k, 2 * k + 1))
    res = build_tree_bidirectional(mp, zone_sets=zones, forced_zone_pairs=fzp, zone_names=names)
    tm = {int(k): tuple(int(x) for x in v) for k, v in res["tree_map"].items()}
    m = pv.read(mp); lab = np.asarray(m.cell_data["Label"], int); cen, area = tri_geom(m); h = float(np.sqrt(area.mean()))
    kids = {c for v in tm.values() for c in v}; root = [k for k in tm if k not in kids][0]
    H = [leaves(tm, c) for c in tm[root]]
    cols = [[leaves(tm, c) for c in tm[hn]] for hn in tm[root]]
    leafpairs = sorted(tuple(sorted(p)) for half in cols for p in half)
    nW4 = [wall(cen, lab, [a], [b], h)[0] for a, b in s["pairs"]]
    ax = unit(np.sum([v * np.sign(v @ nW4[0]) for v in nW4], axis=0))
    nW2, n2 = wall(cen, lab, H[0], H[1], h)
    W3 = [wall(cen, lab, c[0], c[1], h) for c in cols]
    ok = (leafpairs == sorted(tuple(p) for p in s["pairs"]) and acute(nW2, ax) > 60
          and all(acute(n, ax) > 60 and acute(n, nW2) > 60 and k > 30 for n, k in W3))
    rows.append(dict(embryo=name, tree=str(tm), leaf_pairs_ok=leafpairs == sorted(tuple(p) for p in s["pairs"]),
                     W2_vs_axis=round(acute(nW2, ax), 1), W3_vs_axis=";".join(f"{acute(n, ax):.1f}" for n, _ in W3),
                     W2_vs_W3=";".join(f"{acute(n, nW2):.1f}" for n, _ in W3), W3_wall_faces=";".join(str(k) for _, k in W3),
                     all_checks_pass=ok, status=res.get("status", "")[:90]))
    saved[name] = dict(mesh=mp, zones=[{"name": nm, "cells": sorted(int(c) for c in z)} for nm, z in zip(names, zones)],
                       forced_zone_pairs=[{"zone_a": names[a], "zone_b": names[b]} for a, b in fzp],
                       tree_map={str(k): list(v) for k, v in tm.items()})
pd.set_option("display.width", 260); pd.set_option("display.max_colwidth", 70)
df = pd.DataFrame(rows); print(df.drop(columns=["status"]).to_string(index=False)); print(df[["embryo", "status"]].to_string(index=False))
df.to_csv(os.path.join(OUT, "rebuild_checks.csv"), index=False)
json.dump(saved, open(os.path.join(OUT, "rebuilt_lineages.json"), "w"), indent=1)
