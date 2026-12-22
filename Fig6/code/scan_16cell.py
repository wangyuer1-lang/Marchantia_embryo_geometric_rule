"""Minimum-area scan for every 16-cell division event (Fig. 5), keeping the minimum-area normal,
then Δθ / Δφ of observed vs minimum-area normal about the inward (radial) axis.

Scan (as in Methods / Osada's flat-plane method): candidate planes through a fixed point with unit normal
n = (sinθ cosφ, sinθ sinφ, cosθ), θ, φ = 0..180° in 5° steps (37 x 37 = 1369 directions).
Fixed point: mother-cell volume centroid ('Centroid') and observed wall centroid ('Wall centre').
Cross-section area of the mother = sum of the two daughters' cross-sections (daughters tile the mother);
each daughter section area from its closed, outward-oriented surface via the plane-curve Green formula.
Observed normal: smallest PCA axis of the shared-wall points (as wall_metrics.py).
Percentile: % of the 1369 candidate areas smaller than the area of the observed orientation at the same point.
Decomposition about the inward axis u (events.csv 'inward_axis'), normals sign-fixed so n·u >= 0:
  θ = angle(n, u) in 0-90°;  φ = azimuth of n projected on the plane ⟂ u;  Δθ = |θ_obs - θ_min|;
  Δφ = angle between the projected directions, folded to 0-90° (as plotted in Fig. 4d).
Meshes read only. Output: fig5_scan_16cell.csv
"""
from pathlib import Path
import json, sys
import numpy as np
import pandas as pd
import pyvista as pv
from scipy.spatial import cKDTree
from wall_metrics import vol_centroid, wall_points

D = Path(__file__).resolve().parent
SRC = Path(r"<local>/Fig5_inner_outer_reanalysis_20261007")
EV = pd.read_csv(SRC / "events.csv")
from compute_16cell_metrics import mesh_path, surfaces  # same mesh loading as Fig. 5b,c

ang = np.deg2rad(np.arange(0, 181, 5))
TH, PH = np.meshgrid(ang, ang, indexing="ij")
NORMALS = np.c_[(np.sin(TH) * np.cos(PH)).ravel(), (np.sin(TH) * np.sin(PH)).ravel(), np.cos(TH).ravel()]


def oriented(P, F):
    a, b, c = P[F[:, 0]], P[F[:, 1]], P[F[:, 2]]
    if np.einsum("ij,ij->i", a, np.cross(b, c)).sum() < 0:  # make outward
        F = F[:, ::-1]
    return P, F


def section_area(P, F, origin, n):
    """Area of {closed oriented surface} ∩ plane(origin, n), via Σ over cut segments of ½ n·(p1×p2)."""
    d = (P - origin) @ n
    da, db, dc = d[F[:, 0]], d[F[:, 1]], d[F[:, 2]]
    cut = (np.minimum(np.minimum(da, db), dc) < 0) & (np.maximum(np.maximum(da, db), dc) > 0)
    if not cut.any():
        return 0.0
    T = F[cut]; dd = d[T]; X = P[T] - origin
    pts = []
    for i, j in ((0, 1), (1, 2), (2, 0)):
        s = (dd[:, i] < 0) != (dd[:, j] < 0)
        t = np.where(s, dd[:, i] / np.where(s, dd[:, i] - dd[:, j], 1), np.nan)
        pts.append(X[:, i] + t[:, None] * (X[:, j] - X[:, i]))
    pts = np.stack(pts, 1)                      # (m, 3 edges, 3)
    ok = ~np.isnan(pts[..., 0])
    p1 = np.where(ok[:, 0:1], pts[:, 0], pts[:, 1]); p2 = np.where(ok[:, 2:3], pts[:, 2], pts[:, 1])
    tn = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])
    flip = np.einsum("ij,ij->i", np.cross(p2 - p1, n[None, :]), tn) < 0   # orient segments consistently
    p1, p2 = np.where(flip[:, None], p2, p1), np.where(flip[:, None], p1, p2)
    return abs(0.5 * (np.cross(p1, p2) @ n).sum())


def mother_area(A, B, origin, n):
    return section_area(*A, origin, n) + section_area(*B, origin, n)


def scan(A, B, origin, n_obs):
    areas = np.array([mother_area(A, B, origin, n) for n in NORMALS])
    a_obs = mother_area(A, B, origin, n_obs)
    k = int(np.argmin(areas))
    return areas, NORMALS[k], 100.0 * (areas < a_obs).mean(), a_obs


def decompose(n_obs, n_min, u):
    n_obs = n_obs * np.sign(n_obs @ u or 1); n_min = n_min * np.sign(n_min @ u or 1)
    th = lambda n: np.degrees(np.arccos(np.clip(n @ u, -1, 1)))
    proj = lambda n: (n - (n @ u) * u)
    po, pm = proj(n_obs), proj(n_min)
    if np.linalg.norm(po) < 1e-9 or np.linalg.norm(pm) < 1e-9:
        dphi = np.nan
    else:
        c = abs(po @ pm) / (np.linalg.norm(po) * np.linalg.norm(pm))
        dphi = np.degrees(np.arccos(np.clip(c, -1, 1)))   # folded to 0-90
    angle = np.degrees(np.arccos(np.clip(abs(n_obs @ n_min), -1, 1)))
    return th(n_obs), th(n_min), abs(th(n_obs) - th(n_min)), dphi, angle


def run(specs=None, test=False):
    rows = []
    for spec, g in EV.groupby("specimen"):
        if specs and spec not in specs:
            continue
        S = surfaces(mesh_path(spec))
        for _, r in g.iterrows():
            A, B = oriented(*S[int(r.cells_a)]), oriented(*S[int(r.cells_b)])
            cA, VA = vol_centroid(*A); cB, VB = vol_centroid(*B); C = (VA * cA + VB * cB) / (VA + VB)
            w = wall_points(A[0], B[0]); wc = w.mean(0)
            n_obs = np.linalg.eigh((w - wc).T @ (w - wc))[1][:, 0]
            u = np.asarray(json.loads(r.inward_axis), float); u /= np.linalg.norm(u)
            out = dict(event_id=r.event_id, specimen=spec, group=r.group)
            for tag, origin in (("centroid", C), ("wallcentre", wc)):
                areas, n_min, pct, a_obs = scan(A, B, origin, n_obs)
                t_o, t_m, dth, dph, angle = decompose(n_obs, n_min, u)
                out.update({f"{tag}_percentile": pct, f"{tag}_angle_deg": angle, f"{tag}_theta_obs": t_o, f"{tag}_theta_min": t_m,
                            f"{tag}_dtheta": dth, f"{tag}_dphi": dph, f"{tag}_area_obs": a_obs, f"{tag}_area_min": areas.min()})
            if test:
                # check the area routine against pyvista slicing for the observed plane through C
                ref = 0.0
                for P, F in (A, B):
                    m = pv.PolyData(P, np.c_[np.full(len(F), 3), F].ravel()).slice(normal=n_obs, origin=C).strip()
                    L, i = m.lines, 0
                    while i < len(L):
                        k = L[i]; q = np.asarray(m.points)[L[i + 1:i + 1 + k]]; i += k + 1
                        e1 = np.cross(n_obs, [1, 0, 0]); e1 = e1 / np.linalg.norm(e1) if np.linalg.norm(e1) > 1e-6 else np.cross(n_obs, [0, 1, 0]); e2 = np.cross(n_obs, e1)
                        x, y = (q - C) @ e1, (q - C) @ e2; ref += 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
                print("area check  green:", round(mother_area(A, B, C, n_obs), 3), " pyvista slice:", round(ref, 3))
                return pd.DataFrame([out])
            rows.append(out)
            print(spec, r.event_id, r.group, "pct", round(out["centroid_percentile"], 2), "dθ", round(out["centroid_dtheta"], 1), "dφ", round(out["centroid_dphi"], 1), flush=True)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "test":
        print(run(test=True).T)
    else:
        df = run(); df.to_csv(D / "fig5_scan_16cell.csv", index=False); print("saved", len(df))
