"""Fig. 8 deep-cell icons, v2 (2026-11-04): same drawing as fig8_deep_fans.py, but the white wall-centre dot sits a
little lower (WC_OFFSET R below the centroid instead of the 0.205 R median of Fig. 5d) so the two dots separate. Schematic
only. Each icon is written as its own SVG, without text, with the cone in an axes box of known size plus a margin, so the
PPT swap can fit the new cone exactly onto the old one. Output: Fig8_deep_fan_{centroid,wallcentre}_v2.svg (+ check png)."""
from pathlib import Path
import os
import numpy as np, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle
D = Path(__file__).resolve().parent
INK, FAN, MINC = "#000000", "#6E6E6E", "#CC79A7"
DEPTH = 1.95
WC_OFFSET = float(os.environ.get("WC_OFFSET", "0.30"))
def cone(depth, r):
    t = np.linspace(-1, 1, 81)
    return np.r_[np.c_[r * t, depth + 0.12 * r * (1 - t ** 2)], [[0.0, 0.0]]]
def chord(P, p, v):
    out = []
    for sg in (1, -1):
        best = np.inf
        for q0, q1 in zip(P, np.roll(P, -1, 0)):
            e = q1 - q0; M = np.array([[sg * v[0], -e[0]], [sg * v[1], -e[1]]])
            if abs(np.linalg.det(M)) < 1e-12: continue
            t_, s_ = np.linalg.solve(M, q0 - p)
            if t_ > 1e-9 and -1e-9 <= s_ <= 1 + 1e-9: best = min(best, t_)
        out.append(p + sg * best * v)
    return out
R = DEPTH / 2.5
P = cone(DEPTH, R); CEN = np.array([0.0, 0.75 * DEPTH]); WC = CEN - [0.0, WC_OFFSET]
XB, YB = (-R, R), (0.0, DEPTH + 0.12 * R)             # cone bounding box (data units)
M = 0.3                                              # margin around the axes (data units = cm here)
for tag, piv, pink in (("centroid", CEN, 90.0), ("wallcentre", WC, 0.0)):
    w, h = XB[1] - XB[0] + 2 * M, YB[1] - YB[0] + 2 * M
    fig = plt.figure(figsize=(w / 2.54, h / 2.54)); fig.patch.set_alpha(0)
    a = fig.add_axes([M / w, M / h, (XB[1] - XB[0]) / w, (YB[1] - YB[0]) / h]); a.axis("off")
    a.set_xlim(*XB); a.set_ylim(*YB)
    a.add_patch(Polygon(P, closed=True, fc="white", ec="none", zorder=1, clip_on=False))
    for d in np.arange(-48, 49, 8):
        w_ = np.exp(-0.5 * (d / 9.0) ** 2)
        if w_ < 0.04 or d == 0: continue
        th = np.deg2rad(d); e0, e1 = chord(P, WC, np.array([np.cos(th), np.sin(th)]))
        a.plot([e0[0], e1[0]], [e0[1], e1[1]], color=FAN, lw=0.7, alpha=0.12 + 0.75 * w_, zorder=3, clip_on=False)
    th = np.deg2rad(pink); e0, e1 = chord(P, piv, np.array([np.cos(th), np.sin(th)]))
    a.plot([e0[0], e1[0]], [e0[1], e1[1]], color=MINC, lw=1.3, zorder=2.5, solid_capstyle="butt", clip_on=False)
    a.add_patch(Polygon(P, closed=True, fc="none", ec=INK, lw=0.75, zorder=5, clip_on=False))
    a.add_patch(Circle(CEN, 0.075, fc=INK, ec=INK, lw=0.5, zorder=6, clip_on=False))
    a.add_patch(Circle(WC, 0.075, fc="white", ec=INK, lw=0.5, zorder=7, clip_on=False))
    fig.savefig(D / f"Fig8_deep_fan_{tag}_v2.svg", transparent=True)
    fig.savefig(D / f"Fig8_deep_fan_{tag}_v2_check.png", dpi=600, facecolor="white")
    plt.close(fig)
print(f"wall centre {WC_OFFSET} R below the centroid (was 0.205); dot gap edge-to-edge {WC_OFFSET - 0.15:.3f} R")
