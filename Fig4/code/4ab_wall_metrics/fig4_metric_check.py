"""Try to reproduce Fig. 4 'Mean Curvature' and 'Distance' (division_plane_vs_minimal.xlsx, 2-cell sheet)
from the 2-cell meshes, with candidate definitions. Read only.

Methods text: quadratic surface fitted to the wall mesh; mean curvature of the fitted surface multiplied by
the radius of a sphere with half the mother-cell volume. Distance: shortest distance from the mother-cell
centroid to the division surface (Osada thesis), normalisation unknown -> test candidates.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import pyvista as pv
from scipy.spatial import cKDTree

ROOT = Path(r"<local>/MGX_VTU")
T2 = Path(r"<local>/test2")
FIG4 = Path(r"<local>/division_plane_vs_minimal.xlsx")


def load(f):
    s = pv.read(str(f)).extract_surface(algorithm="dataset_surface").triangulate()
    return np.asarray(s.points, float), s.faces.reshape(-1, 4)[:, 1:]


def vol_centroid(P, F):
    a, b, c = P[F[:, 0]], P[F[:, 1]], P[F[:, 2]]
    v6 = np.einsum("ij,ij->i", a, np.cross(b, c))
    return ((a + b + c) * v6[:, None]).sum(0) / (4 * v6.sum()), abs(v6.sum() / 6)


def wall_points(pA, pB):
    h = float(np.median(cKDTree(pA).query(pA, k=2)[0][:, 1]))
    dA, _ = cKDTree(pB).query(pA); dB, _ = cKDTree(pA).query(pB)
    return np.vstack([pA[dA < 1.5 * h], pB[dB < 1.5 * h]])


def quad_curv(w):
    c = w.mean(0); U = np.linalg.eigh((w - c).T @ (w - c))[1]
    q = (w - c) @ U[:, ::-1]          # x, y in-plane, z normal
    x, y, z = q.T
    A = np.c_[x * x, x * y, y * y, x, y, np.ones_like(x)]
    a, b, cc, d, e, f = np.linalg.lstsq(A, z, rcond=None)[0]
    # mean curvature of z = f(x, y) at the wall centre (0, 0)
    fx, fy, fxx, fxy, fyy = d, e, 2 * a, b, 2 * cc
    H = ((1 + fy ** 2) * fxx - 2 * fx * fy * fxy + (1 + fx ** 2) * fyy) / (2 * (1 + fx ** 2 + fy ** 2) ** 1.5)
    # also the curvature averaged over the wall points
    Hs = []
    for xi, yi in zip(x, y):
        gx, gy = 2 * a * xi + b * yi + d, b * xi + 2 * cc * yi + e
        Hs.append(((1 + gy ** 2) * fxx - 2 * gx * gy * fxy + (1 + gx ** 2) * fyy) / (2 * (1 + gx ** 2 + gy ** 2) ** 1.5))
    return abs(H), abs(np.mean(Hs)), c, U[:, 0]


rows = []
div1 = pd.read_csv(T2 / "plane_centroid_offset_all.csv"); div1 = div1[div1.stage == "2cell"]
for _, r in div1.iterrows():
    d = ROOT / "2cell" / r.embryo
    A, B = load(d / f"{int(r.child_a)}__mgx.vtu"), load(d / f"{int(r.child_b)}__mgx.vtu")
    cA, VA = vol_centroid(*A); cB, VB = vol_centroid(*B)
    V = VA + VB; C = (VA * cA + VB * cB) / V
    w = wall_points(A[0], B[0])
    H0, Hm, cw, n = quad_curv(w)
    R_full = (3 * V / (4 * np.pi)) ** (1 / 3); R_half = (3 * V / 2 / (4 * np.pi)) ** (1 / 3)
    dmin = cKDTree(w).query(C)[0]; dplane = abs((C - cw) @ n)
    rows.append(dict(embryo=r.embryo, H0_half=H0 * R_half, Hm_half=Hm * R_half, H0_full=H0 * R_full,
                     dmin_half=dmin / R_half, dmin_full=dmin / R_full, dplane_half=dplane / R_half, dplane_full=dplane / R_full))
res = pd.DataFrame(rows)
fig4 = pd.read_excel(FIG4, sheet_name="2cell")
res.to_csv(Path(__file__).with_name("fig4_metric_check_2cell.csv"), index=False)
print("n mesh events", len(res), " n Fig4", len(fig4))
f_curv, f_dist = np.sort(fig4["Mean Curvature"].values), np.sort(fig4["Distance"].values)
for col in res.columns[1:]:
    v = np.sort(res[col].values)
    ref = f_curv if col.startswith("H") else f_dist
    k = min(len(v), len(ref))
    print(f"{col:12s} median {np.median(v):.4f} (Fig4 {np.median(ref):.4f})  sorted-rank corr "
          f"{np.corrcoef(v[:k], ref[:k])[0, 1]:.3f}  ratio of medians {np.median(v) / np.median(ref):.2f}")
