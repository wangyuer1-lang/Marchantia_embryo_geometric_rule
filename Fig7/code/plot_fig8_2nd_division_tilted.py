"""Fig. 8 (bw) "2nd division" icon, tilted version (2026-11-02), drawn in Fig8_bw_assembled_editable.pptx slide
coordinates (16.9 x 11.29 cm, y down) so it drops onto the old icon (outline box read from the PPT: left 6.4293,
top 0.8689, 1.3861 x 1.7956 cm).
  1st wall: through the zygote volume centroid, tilted 8.7 deg (routeA real-wall ring median, n=29), as in Fig. 4d v4.
  Pink: minimum-area plane through each half's centroid, at its mean measured angle to the 1st wall (4-cell, n=24 per
        half: hypobasal 84.0 deg, epibasal 83.1 deg), leaned away from the body axis as in Fig. 4d.
  Fan: unchanged schematic spread of plot_fig8_v2.py (sigma 9 deg, step 8 deg, black, alpha 0.12 + 0.75 w), not data.
Output: Fig8_bw_2nd_tilted_page_forPPT.svg (+ _check.png). Inputs read-only.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle

D = Path(__file__).resolve().parent
INK, FAN, MINC = "#000000", "#000000", "#CC79A7"
W, H = 16.9, 11.28889
CX, TOP, BOX_H = 6.4293 + 1.3861 / 2, 0.8689, 1.7956
B_, A_, K = 0.9, 0.677, 0.224
CY = TOP + BOX_H / 2
ROUTEA = pd.read_csv(r"<local>/routeA_2cell_master.csv")
SEC = pd.read_csv(r"<local>/second_minplane_results.csv")
TILT1 = ROUTEA.angle_obs.median()
PM = {"upper": 90 - SEC[SEC.half == "upper"].minplane_vs_1st_deg.mean(),   # hypobasal (round end)
      "lower": 90 - SEC[SEC.half == "lower"].minplane_vs_1st_deg.mean()}   # epibasal (tapered end)

prof = lambda s: A_ * np.sqrt(np.clip(1 - s * s, 0, None)) * (1 + K * s)
s = np.linspace(-1, 1, 301)
EGG = np.r_[np.c_[prof(s), B_ * s], np.c_[-prof(s[::-1]), B_ * s[::-1]]]          # local frame, y up, round end up
ss = np.linspace(-1, 1, 20001); r2 = (1 - ss * ss) * (1 + K * ss) ** 2
P0 = np.array([0.0, B_ * (ss * r2).sum() / r2.sum()])                            # zygote volume centroid
page = lambda P: np.c_[CX + np.asarray(P)[..., 0], CY - np.asarray(P)[..., 1]] if np.ndim(P) == 2 else np.array([CX + P[0], CY - P[1]])


def clip_half(P, p0, nrm):
    out = []
    for a, b in zip(P, np.roll(P, -1, 0)):
        da, db = (a - p0) @ nrm, (b - p0) @ nrm
        if da >= 0: out.append(a)
        if da * db < 0: out.append(a + da / (da - db) * (b - a))
    return np.array(out)


def centroid(P):
    x, y = P[:, 0], P[:, 1]; c = x * np.roll(y, -1) - np.roll(x, -1) * y
    return np.array([((x + np.roll(x, -1)) * c).sum(), ((y + np.roll(y, -1)) * c).sum()]) / (3 * c.sum())


def chord(Q, p, v):
    ts = []
    for q0, q1 in zip(Q, np.roll(Q, -1, 0)):
        e = q1 - q0; M = np.array([[v[0], -e[0]], [v[1], -e[1]]])
        if abs(np.linalg.det(M)) < 1e-12: continue
        t, w = np.linalg.solve(M, q0 - p)
        if -1e-9 <= w <= 1 + 1e-9: ts.append(t)
    ts = np.array(ts)
    return p + ts[ts > 0].min() * v, p + ts[ts < 0].max() * v


def draw(ax):
    a = np.deg2rad(TILT1); wdir = np.array([np.cos(a), np.sin(a)]); nrm = np.array([-wdir[1], wdir[0]])
    ax.add_patch(Polygon(page(EGG), closed=True, fc="#FFFFFF", ec="none", zorder=1))
    w0, w1 = chord(EGG, P0, wdir)
    ax.plot(*page(np.array([w0, w1])).T, color=INK, lw=0.8, zorder=5, solid_capstyle="butt")
    perp = np.rad2deg(np.arctan2(nrm[1], nrm[0]))
    for half, side in (("upper", nrm), ("lower", -nrm)):
        Q = clip_half(EGG, P0, side); g = centroid(Q)
        base = perp + np.sign(perp - 90) * PM[half]                 # leaned away from the body axis
        for d in np.arange(-48, 49, 8):
            wt = np.exp(-0.5 * (d / 9) ** 2)
            if wt < 0.04 or d == 0: continue
            th = np.deg2rad(base + d); e0, e1 = chord(Q, g, np.array([np.cos(th), np.sin(th)]))
            ax.plot(*page(np.array([e0, e1])).T, color=FAN, lw=0.7, alpha=0.12 + 0.75 * wt, zorder=3)
        th = np.deg2rad(base); e0, e1 = chord(Q, g, np.array([np.cos(th), np.sin(th)]))
        ax.plot(*page(np.array([e0, e1])).T, color=MINC, lw=1.3, zorder=2.5)
        ax.add_patch(Circle(page(g), 0.035, color=INK, zorder=6))
        print(half, f"pink {PM[half]:.1f} deg off wall-perpendicular, pivot {np.round(page(g), 3)}")
    ax.add_patch(Polygon(page(EGG), closed=True, fc="none", ec=INK, lw=0.8, zorder=7))


print(f"1st wall tilt {TILT1:.1f} deg through zygote centroid (s = {P0[1] / B_:.4f})")
fig = plt.figure(figsize=(W / 2.54, H / 2.54)); fig.patch.set_alpha(0)
ax = fig.add_axes([0, 0, 1, 1]); ax.patch.set_alpha(0); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.set_aspect("equal"); ax.axis("off")
draw(ax)
fig.savefig(D / "Fig8_bw_2nd_tilted_page_forPPT.svg", transparent=True)
fig2 = plt.figure(figsize=(3, 3)); a2 = fig2.add_axes([0, 0, 1, 1]); a2.set_xlim(CX - 1.1, CX + 1.1); a2.set_ylim(CY + 1.1, CY - 1.1)
a2.set_aspect("equal"); a2.axis("off"); draw(a2)
fig2.savefig(D / "Fig8_bw_2nd_tilted_check.png", dpi=300, facecolor="white")
print("saved")
