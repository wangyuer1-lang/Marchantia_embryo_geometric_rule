"""Zones for the full 8-cell lineage, then the bidirectional rebuild (as in the GUI), then checks.

Third division (W4): upper | lower sister, from the image (suspensor = +y) - true_W4_pairs.json.
First vs second vertical division (W2 vs W3): NOT decided here by hand. The software's own predict_division on the whole
embryo returns ranked candidate rings; the highest-ranked candidate that keeps every upper/lower column intact is taken
as W2 (its two sides = the two halves). If no candidate qualifies, the two possible vertical splits are scored with the
software's division_ring and the better one (roughness, then thickness, as the tool ranks) is used. The column split
inside each half is then the only split that keeps columns intact.
Zones (all levels) + Forced Zone Pairs are written in the GUI's format to rebuilt_lineages_full.json. Read-only on meshes.
"""
import sys, os, json, itertools
sys.path.insert(0, r"<local>/plant_cell_lineage_builder_v12")
import numpy as np, pandas as pd, pyvista as pv
from scipy.spatial import cKDTree
from lineage_builder.engine import build_tree_bidirectional, predict_division, division_ring

VAL = r"<local>/8 cell"
OUT = os.path.dirname(os.path.abspath(__file__))
sol = json.load(open(os.path.join(OUT, "true_W4_pairs.json")))
unit = lambda v: v / (np.linalg.norm(v) + 1e-12)
acute = lambda a, b: float(np.degrees(np.arccos(abs(float(np.clip(np.dot(unit(a), unit(b)), -1, 1))))))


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
    mp = os.path.join(VAL, name + ".vtu"); m = pv.read(mp)
    lab = np.asarray(m.cell_data["Label"], int); cc = m.cell_centers().points; aa = m.compute_cell_sizes()["Area"]
    h = float(np.sqrt(aa.mean())); upper = set(s["upper"])
    cols = [tuple(p) for p in s["pairs"]]                               # 4 columns (upper+lower sisters)
    colof = {c: i for i, p in enumerate(cols) for c in p}
    pred = predict_division(cc, aa, lab, top_k=10)
    cands = pred.get("candidates") or [pred]
    choice, how = None, ""
    for r, cnd in enumerate(cands):
        A = set(int(x) for x in cnd["side_a"])
        if len(A) == 4 and all(set(p) <= A or not (set(p) & A) for p in cols):
            choice, how = sorted(A), f"predict_division candidate rank {r + 1} of {len(cands)}"
            break
    if choice is None:                                                   # score the two vertical options with the tool
        opts = []
        for i, j in ((0, 1), (0, 2), (0, 3)):
            A = sorted(set(cols[i]) | set(cols[j])); B = sorted(set(lab[lab > 0]) - set(A))
            nA, kA = wall(cc, lab, A, B, h)
            if kA < 30:                                                  # diagonal columns share no wall: not a split
                continue
            ring = division_ring(cc, aa, lab, None, A)
            opts.append((ring.get("roughness", np.inf), ring.get("thickness", np.inf), A))
        opts.sort(key=lambda t: (t[0], t[1])); choice = opts[0][2]; how = "division_ring score of the 2 vertical options"
    H1 = choice; H2 = sorted(set(colof) - set(H1))
    halves = [H1, H2]
    colpairs = [[c for c in cols if set(c) <= set(Hk)] for Hk in halves]
    # zones in GUI format; forced pairs at every level
    zones, fzp = [], []
    def add(cells):
        zones.append({"name": f"Zone {len(zones) + 1}", "cells": sorted(int(c) for c in cells)}); return zones[-1]["name"]
    a, b = add(H1), add(H2); fzp.append((a, b))
    for cp in colpairs:
        a, b = add(cp[0]), add(cp[1]); fzp.append((a, b))
    for p in cols:
        u, l = (p[0], p[1]) if p[0] in upper else (p[1], p[0])
        a, b = add([u]), add([l]); fzp.append((a, b))
    names = [z["name"] for z in zones]; idx = {n: i for i, n in enumerate(names)}
    res = build_tree_bidirectional(mp, zone_sets=[set(z["cells"]) for z in zones],
                                   forced_zone_pairs=[(idx[x], idx[y]) for x, y in fzp], zone_names=names)
    tm = {int(k): tuple(int(x) for x in v) for k, v in res["tree_map"].items()}
    kids = {c for v in tm.values() for c in v}; root = [k for k in tm if k not in kids][0]
    got_halves = sorted(sorted(leaves(tm, c)) for c in tm[root])
    got_pairs = sorted(tuple(sorted(tm[n])) for n in tm if all(c not in tm for c in tm[n]))
    cen = cc
    nW4 = [wall(cen, lab, list(p), [], h)[0] if False else wall(cen, lab, [p[0]], [p[1]], h)[0] for p in cols]
    ax = unit(np.sum([v * np.sign(v @ nW4[0]) for v in nW4], axis=0))
    nW2, _ = wall(cen, lab, H1, H2, h)
    W3 = [wall(cen, lab, cp[0], cp[1], h) for cp in colpairs]
    ok = (got_halves == sorted([sorted(H1), sorted(H2)]) and got_pairs == sorted(tuple(sorted(p)) for p in cols)
          and acute(nW2, ax) > 60 and all(acute(n, ax) > 60 and acute(n, nW2) > 60 and k > 30 for n, k in W3))
    rows.append(dict(embryo=name, halves=str(halves), W2_choice=how, tree=str(tm), tree_matches_zones=ok,
                     W2_vs_axis=round(acute(nW2, ax), 1), W3_vs_axis=";".join(f"{acute(n, ax):.1f}" for n, _ in W3),
                     W2_vs_W3=";".join(f"{acute(n, nW2):.1f}" for n, _ in W3)))
    saved[name] = dict(mesh=mp, zones=zones, forced_zone_pairs=[{"zone_a": x, "zone_b": y} for x, y in fzp],
                       tree_map={str(k): list(v) for k, v in tm.items()}, build=res)
pd.set_option("display.width", 260); pd.set_option("display.max_colwidth", 60)
df = pd.DataFrame(rows); print(df.to_string(index=False)); df.to_csv(os.path.join(OUT, "rebuild_full_checks.csv"), index=False)
json.dump({k: {kk: vv for kk, vv in v.items() if kk != "build"} for k, v in saved.items()},
          open(os.path.join(OUT, "rebuilt_lineages_full.json"), "w"), indent=1)
import pickle; pickle.dump(saved, open(os.path.join(OUT, "rebuilt_lineages_full.pkl"), "wb"))
