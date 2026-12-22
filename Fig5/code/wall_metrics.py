"""Wall metrics shared by the Fig. 4 reproduction check and the Fig. 5 16-cell computation.

mean curvature : quadratic surface z = ax^2 + bxy + cy^2 + dx + ey + f fitted to the shared-wall points in
                 the wall's PCA frame; mean curvature at the wall centre, |H| x R_half,
                 R_half = radius of a sphere with half the mother-cell volume (Methods text).
distance       : shortest distance from the mother-cell volume centroid to the shared-wall points / R,
                 R = radius of a sphere with the mother-cell volume (best match to Fig. 4 values).
"""
import numpy as np
from scipy.spatial import cKDTree


def vol_centroid(P, F):
    a, b, c = P[F[:, 0]], P[F[:, 1]], P[F[:, 2]]
    v6 = np.einsum("ij,ij->i", a, np.cross(b, c))
    return ((a + b + c) * v6[:, None]).sum(0) / (4 * v6.sum()), abs(v6.sum() / 6)


def wall_points(pA, pB):
    h = float(np.median(cKDTree(pA).query(pA, k=2)[0][:, 1]))
    if h == 0:  # duplicated vertices: use distinct positions
        u = np.unique(np.round(pA, 6), axis=0); h = float(np.median(cKDTree(u).query(u, k=2)[0][:, 1]))
    dA, _ = cKDTree(pB).query(pA); dB, _ = cKDTree(pA).query(pB)
    return np.vstack([pA[dA < 1.5 * h], pB[dB < 1.5 * h]])


def mean_curvature(w):
    c = w.mean(0); U = np.linalg.eigh((w - c).T @ (w - c))[1]
    x, y, z = ((w - c) @ U[:, ::-1]).T
    a, b, cc, d, e, _ = np.linalg.lstsq(np.c_[x * x, x * y, y * y, x, y, np.ones_like(x)], z, rcond=None)[0]
    H = ((1 + e ** 2) * 2 * a - 2 * d * e * b + (1 + d ** 2) * 2 * cc) / (2 * (1 + d ** 2 + e ** 2) ** 1.5)
    return abs(H)


def metrics(A, B):
    """A, B: (points, faces) of the two daughter surfaces."""
    cA, VA = vol_centroid(*A); cB, VB = vol_centroid(*B)
    V = VA + VB; C = (VA * cA + VB * cB) / V
    w = wall_points(A[0], B[0])
    R_full = (3 * V / (4 * np.pi)) ** (1 / 3); R_half = (3 * V / 2 / (4 * np.pi)) ** (1 / 3)
    return dict(mean_curvature=mean_curvature(w) * R_half, distance=cKDTree(w).query(C)[0] / R_full, n_wall=len(w))
