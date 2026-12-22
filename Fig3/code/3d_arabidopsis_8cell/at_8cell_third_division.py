"""Arabidopsis 8-cell embryo proper: third division of the apical-cell lineage (4 -> 8 cells, transverse wall W4)
against the first (W2) and second (W3) apical-cell divisions, real-wall method as in the Marchantia analysis and
in '4cell analysis/analyze_second_vs_third.py'. Counting follows Fig. 3 (b)-(d): divisions of the apical cell
(W2 = 1st, W3 = 2nd, W4 = 3rd); the zygote wall is not used.

Steps per embryo (8-cell meshes from 3D_Mesh_Database, read only):
  1. Tier wall W4: of the 35 4|4 bipartitions, keep the three largest planar interfaces (octant walls). The tier
     wall is the one whose normal has a FLAT cap at one end (basal scar to the suspensor), as for the 4-cell
     basal-cap detection.
  2. W2 / W3: Lineage Builder top-down split (predict_division) of each tier's 4 cells gives the 2|2 partition =
     W2 (as at the 4-cell stage). Upper and lower tiers must agree (consistency check).
  3. Events: each quadrant column (upper cell u, lower sister l = largest contact across W4) is one W4 event.
     angle_3rd_vs_1st = W4(u|l) vs W2 (interface between the two halves); angle_3rd_vs_2nd = W4(u|l) vs W3 of its
     half (interface between its column and the sister column).
"""
import sys, glob, os, itertools
sys.path.insert(0, r"<local>/plant_cell_lineage_builder_v3_step")
import numpy as np, pandas as pd, pyvista as pv
from scipy.spatial import cKDTree
from lineage_builder.engine import predict_division

SPEC = r"<local>/01_specimens"
OUT = os.path.dirname(os.path.abspath(__file__))
unit = lambda v: v / (np.linalg.norm(v) + 1e-12)
acute = lambda a, b: float(np.degrees(np.arccos(abs(float(np.clip(np.dot(unit(a), unit(b)), -1, 1))))))


def tri_geom(m):
    pts = np.asarray(m.points, float)
    try:
        tri = np.asarray(m.cell_connectivity).reshape(m.n_cells, 3)
    except Exception:
        tri = np.asarray(m.cells).reshape(m.n_cells, 4)[:, 1:]
    v0, v1, v2 = pts[tri[:, 0]], pts[tri[:, 1]], pts[tri[:, 2]]
    nr = np.cross(v1 - v0, v2 - v0)
    return (v0 + v1 + v2) / 3.0, nr / (np.linalg.norm(nr, axis=1)[:, None] + 1e-12), 0.5 * np.linalg.norm(nr, axis=1)


def wall_pts(cc, lab, A, B, h, eps=0.5):
    iA = np.where(np.isin(lab, list(A)))[0]; iB = np.where(np.isin(lab, list(B)))[0]
    d, _ = cKDTree(cc[iB]).query(cc[iA], k=1)
    return cc[iA][d < eps * h]


def wall(cc, lab, A, B, h):
    """Real wall = faces of A near-coincident with B; normal = PCA thinnest axis (as in the 4-cell script)."""
    for eps in (0.25, 0.5, 1.0):
        w = wall_pts(cc, lab, A, B, h, eps)
        if len(w) >= 10:
            break
    X = w - w.mean(0); ev, V = np.linalg.eigh(X.T @ X)
    return unit(V[:, 0]), len(w), float(np.sqrt(ev[0] / len(w)))


rows, emb_rows = [], []
for f in sorted(glob.glob(os.path.join(SPEC, "At_Embryo_8cell_*", "processed", "meshes", "*.vtu"))):
    emb = os.path.basename(f).replace(".vtu", "")
    m = pv.read(f); lab = np.asarray(m.cell_data["Label"], int); cells = sorted(np.unique(lab))
    if len(cells) != 8:
        print("skip", emb, len(cells)); continue
    cen, nrm, area = tri_geom(m); h = float(np.sqrt(area.mean())); O = cen.mean(0)
    cc = m.cell_centers().points; aa = m.compute_cell_sizes()["Area"]

    # ---- 1) three octant walls among the 4|4 bipartitions
    cand = []
    for A in itertools.combinations(cells[1:], 3):
        A = (cells[0],) + A; B = tuple(c for c in cells if c not in A)
        n, npts, rough = wall(cc, lab, A, B, h)
        cand.append(dict(A=A, B=B, n=n, npts=npts, rough=rough / h))
    cand.sort(key=lambda d: -d["npts"])
    top = []
    for c in cand:                                   # largest walls that are mutually ~orthogonal
        if all(acute(c["n"], t["n"]) > 60 for t in top):
            top.append(c)
        if len(top) == 3:
            break

    # skin faces, outward normals
    dd, nn = cKDTree(cen).query(cen, k=8); dmin = np.full(len(cen), np.inf)
    for col in range(1, 8):
        diff = lab[nn[:, col]] != lab; upd = diff & (dd[:, col] < dmin); dmin[upd] = dd[upd, col]
    skin = dmin > 0.5 * h
    sc, sn = cen[skin], nrm[skin].copy()
    flip = np.einsum("ij,ij->i", sn, sc - O) < 0; sn[flip] = -sn[flip]

    def cap_flat(ax):
        sel = (sn @ ax) > 0.55
        if sel.sum() < 20:
            return np.inf
        X = sc[sel] - sc[sel].mean(0); n = unit(np.linalg.eigh(X.T @ X)[1][:, 0])
        return float(np.std(X @ n)) / h

    for t in top:
        fp, fm = cap_flat(t["n"]), cap_flat(-t["n"])
        t["cap_min"], t["cap_max"] = min(fp, fm), max(fp, fm)
        t["basal_sign"] = 1 if fp < fm else -1
    tier = min(top, key=lambda t: t["cap_min"])        # flattest end = basal scar -> tier wall
    others = sorted(top, key=lambda t: t["cap_min"])
    upper_lower = [tier["A"], tier["B"]]
    # basal side: the group lying on the basal (flat) end of the tier normal
    side = lambda G: float(np.mean([np.dot(cc[lab == c].mean(0) - O, tier["n"]) for c in G]))
    basal_grp = tier["A"] if np.sign(side(tier["A"])) == tier["basal_sign"] else tier["B"]
    apical_grp = tier["B"] if basal_grp == tier["A"] else tier["A"]

    # ---- 2) W2 partition from each tier with the Lineage Builder split
    def tier_split(G):
        sel = np.isin(lab, list(G))
        p = predict_division(cc[sel], aa[sel], lab[sel])
        return sorted(p["side_a"]), sorted(p["side_b"]), p["completeness"]

    # sister across the tier wall = largest contact
    def contact(a, b):
        return len(wall_pts(cc, lab, [a], [b], h, 0.5))
    sis = {u: max(basal_grp, key=lambda l: contact(u, l)) for u in apical_grp}
    ua, ub, comp_u = tier_split(apical_grp)
    la, lb, comp_l = tier_split(basal_grp)
    mapped = sorted(sis[u] for u in ua)
    consistent = mapped in (sorted(la), sorted(lb)) and len(set(sis.values())) == 4
    halfA = list(ua) + [sis[u] for u in ua]; halfB = list(ub) + [sis[u] for u in ub]
    nW2, nptW2, _ = wall(cc, lab, halfA, halfB, h)
    for half_cols in ((ua, ub), (ub, ua)):
        cols = half_cols[0]
        if len(cols) != 2:
            continue
        c1 = [cols[0], sis[cols[0]]]; c2 = [cols[1], sis[cols[1]]]
        nW3, nptW3, _ = wall(cc, lab, c1, c2, h)
        for u in cols:
            nW4, nptW4, _ = wall(cc, lab, [u], [sis[u]], h)
            rows.append(dict(embryo=emb, third_pair=f"{u}|{sis[u]}",
                             angle_3rd_vs_1st=acute(nW4, nW2), angle_3rd_vs_2nd=acute(nW4, nW3),
                             angle_2nd_vs_1st=acute(nW3, nW2),
                             n_wall_W2=nptW2, n_wall_W3=nptW3, n_wall_W4=nptW4,
                             species="Arabidopsis", lineage="apical", stage="8-cell"))
    emb_rows.append(dict(embryo=emb, tier_wall=f"{''.join(map(str, apical_grp))}|{''.join(map(str, basal_grp))}",
                         cap_flat_basal=round(tier["cap_min"], 2),
                         cap_flat_other_walls=";".join(f"{t['cap_min']:.2f}" for t in others if t is not tier),
                         W2_split_upper=f"{ua}|{ub}", W2_split_lower=f"{la}|{lb}",
                         tiers_consistent=consistent, completeness_upper=round(comp_u, 3), completeness_lower=round(comp_l, 3),
                         octant_angles=";".join(f"{acute(a['n'], b['n']):.1f}" for a, b in itertools.combinations(top, 2))))

df = pd.DataFrame(rows); em = pd.DataFrame(emb_rows)
df.to_csv(os.path.join(OUT, "arabidopsis_8cell_third_division_angles_by_event.csv"), index=False)
em.to_csv(os.path.join(OUT, "arabidopsis_8cell_lineage_checks.csv"), index=False)
pd.set_option("display.width", 250)
print(em.to_string(index=False))
print()
print(df[["embryo", "third_pair", "angle_3rd_vs_1st", "angle_3rd_vs_2nd", "angle_2nd_vs_1st", "n_wall_W4"]].round(1).to_string(index=False))
for c in ("angle_3rd_vs_1st", "angle_3rd_vs_2nd", "angle_2nd_vs_1st"):
    q = df[c].quantile([.25, .5, .75])
    print(f"{c}: median {q[.5]:.1f}  IQR {q[.25]:.1f}-{q[.75]:.1f}  range {df[c].min():.1f}-{df[c].max():.1f}  n={len(df)}")
