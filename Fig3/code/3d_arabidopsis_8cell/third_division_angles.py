"""Third division of the Arabidopsis apical-cell lineage (8-cell embryo proper) vs the first and second divisions,
from the 8 corrected lineages saved in the authors' lineage project (rebuilt_lineages_full.json = what was written into
Local_Research_Library.lbw). Real-wall method as in the Marchantia analysis: wall = faces of group A near-coincident
with group B, normal = PCA thinnest axis; acute angle between normals.
  W2 (1st division)  = wall between the two halves (root split)
  W3 (2nd division)  = wall between the two columns of a half (one per half)
  W4 (3rd division)  = wall inside each upper/lower sister pair (4 per embryo)
Per W4 event: angle_3rd_vs_1st = W4 vs W2; angle_3rd_vs_2nd = W4 vs the W3 of its own half. Read-only.
"""
import os, json
import numpy as np, pandas as pd, pyvista as pv
from scipy.spatial import cKDTree

OUT = os.path.dirname(os.path.abspath(__file__))
lin = json.load(open(os.path.join(OUT, "rebuilt_lineages_full.json")))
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


rows = []
for name, rec in lin.items():
    tm = {int(k): tuple(v) for k, v in rec["tree_map"].items()}
    m = pv.read(rec["mesh"]); lab = np.asarray(m.cell_data["Label"], int)
    cen = m.cell_centers().points; h = float(np.sqrt(m.compute_cell_sizes()["Area"].mean()))
    kids = {c for v in tm.values() for c in v}; root = [k for k in tm if k not in kids][0]
    h1, h2 = tm[root]
    nW2, k2 = wall(cen, lab, leaves(tm, h1), leaves(tm, h2), h)
    for half in (h1, h2):
        c1, c2 = tm[half]
        nW3, k3 = wall(cen, lab, leaves(tm, c1), leaves(tm, c2), h)
        for col in (c1, c2):
            a, b = tm[col]
            nW4, k4 = wall(cen, lab, [a], [b], h)
            rows.append(dict(embryo=name, third_pair=f"{a}|{b}", angle_3rd_vs_1st=acute(nW4, nW2),
                             angle_3rd_vs_2nd=acute(nW4, nW3), angle_2nd_vs_1st=acute(nW3, nW2),
                             n_wall_W2=k2, n_wall_W3=k3, n_wall_W4=k4, species="Arabidopsis", lineage="apical", stage="8-cell"))
df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, "arabidopsis_8cell_third_division_angles_by_event.csv"), index=False)
print(df[["embryo", "third_pair", "angle_3rd_vs_1st", "angle_3rd_vs_2nd", "angle_2nd_vs_1st", "n_wall_W4"]].round(1).to_string(index=False))
print()
for c in ("angle_3rd_vs_1st", "angle_3rd_vs_2nd", "angle_2nd_vs_1st"):
    s = df[c] if c != "angle_2nd_vs_1st" else df.drop_duplicates(["embryo", "angle_2nd_vs_1st"])[c]
    q = s.quantile([.25, .5, .75])
    print(f"{c}: n={len(s)}  median {q[.5]:.1f}  IQR {q[.25]:.1f}-{q[.75]:.1f}  range {s.min():.1f}-{s.max():.1f}")
