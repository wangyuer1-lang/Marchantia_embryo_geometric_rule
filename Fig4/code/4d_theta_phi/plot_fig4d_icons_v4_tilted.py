"""Fig. 4(d) epibasal / hypobasal side-view icons v4 (2026-11-02).
First wall drawn through the zygote volume centroid at the median real-wall ring tilt of the 1st division (routeA angle_obs, 2-cell, n=29: 8.7 deg).
Pink = minimum-area plane through the mother centroid, drawn at its MEAN measured angle to the actual 1st wall
(4-cell, n=24 per half, second_minplane_results.csv). Grey = each cell's actual 2nd wall at its own measured
angle to the 1st wall. Angles are unsigned: deviations from wall-perpendicular, alternated to the two sides.
Pink is leaned from wall-perpendicular AWAY from the body axis (2026-11-02; in the side-view sign check, 17/24 min planes per half lean this way, but the 4-cell long axis is uncertain).
Inputs read-only. Outputs: Fig4d_icons_v4_tilted_preview.png, Fig4d_icons_v4_tilted_forPPT.svg
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle

D = Path(__file__).resolve().parent
INK, FILL, FAN, MINC = "#4D4D4D", "#F2F2F2", "#6E6E6E", "#CC79A7"
EPI, HYPO = "#F6DCA3", "#C2DDEE"
FIRST = pd.read_csv(r"<local>/Fig_angle_histogram_data_raw_2cell_G1.csv")
SEC = pd.read_csv(r"<local>/second_minplane_results.csv")
ROUTEA = pd.read_csv(r"<local>/routeA_2cell_master.csv")
TILT1 = ROUTEA.angle_obs.median()                      # 2026-11-02: real-wall ring tilt, median 8.7 deg (n=29); pink away from body axis
HALF = {"epi": "lower", "hypo": "upper"}               # epibasal = tapered pole = 'lower' in the pair table

K = 0.224
prof = lambda s, a_: a_ * np.sqrt(np.clip(1 - s * s, 0, None)) * (1 + K * s)
B_, A_ = 0.425, 0.32


def egg(cx, cy, n=361):
    s = np.linspace(-1, 1, n)                          # y up: s=+1 rounded top, s=-1 tapered bottom
    return np.r_[np.c_[cx + prof(s, A_), cy + B_ * s], np.c_[cx - prof(s[::-1], A_), cy + B_ * s[::-1]]]


def clip_half(P, p0, nrm):
    """Sutherland-Hodgman: keep (X - p0).nrm >= 0."""
    out = []
    for a, b in zip(P, np.roll(P, -1, 0)):
        da, db = (a - p0) @ nrm, (b - p0) @ nrm
        if da >= 0: out.append(a)
        if da * db < 0: out.append(a + da / (da - db) * (b - a))
    return np.array(out)


def centroid(P):
    x, y = P[:, 0], P[:, 1]; c = x * np.roll(y, -1) - np.roll(x, -1) * y
    A = c.sum() / 2
    return np.array([((x + np.roll(x, -1)) * c).sum(), ((y + np.roll(y, -1)) * c).sum()]) / (6 * A)


def chord(Q, p, v):
    ts = []
    for q0, q1 in zip(Q, np.roll(Q, -1, 0)):
        e = q1 - q0; M = np.array([[v[0], -e[0]], [v[1], -e[1]]])
        if abs(np.linalg.det(M)) < 1e-12: continue
        t, w = np.linalg.solve(M, q0 - p)
        if -1e-9 <= w <= 1 + 1e-9: ts.append(t)
    ts = np.array(ts)
    return p + ts[ts > 0].min() * v, p + ts[ts < 0].max() * v


def icon(ax, xc, yc, kind, scale=1.0):
    P = egg(xc, yc)
    a = np.deg2rad(TILT1)
    wdir = np.array([np.cos(a), np.sin(a)])            # 1st wall direction, tilted from horizontal
    nrm = np.array([-wdir[1], wdir[0]])                # wall normal pointing to the rounded (upper) side
    # 1st wall through the zygote's 3D volume centroid (solid of revolution of prof), as in v3
    ss = np.linspace(-1, 1, 20001); r2 = (1 - ss * ss) * (1 + K * ss) ** 2
    p0 = np.array([xc, yc + B_ * (ss * r2).sum() / r2.sum()])
    half = clip_half(P, p0, -nrm if kind == "epi" else nrm)
    other = clip_half(P, p0, nrm if kind == "epi" else -nrm)
    ax.add_patch(Polygon(other, closed=True, fc=FILL, ec="none", zorder=1))
    ax.add_patch(Polygon(half, closed=True, fc=EPI if kind == "epi" else HYPO, ec="none", zorder=1.5))
    w0, w1 = chord(P, p0, wdir)
    ax.plot([w0[0], w1[0]], [w0[1], w1[1]], color=INK, lw=0.6 * scale, zorder=5)
    g = centroid(half)
    rows = SEC[SEC.half == HALF[kind]]
    perp = np.rad2deg(np.arctan2(nrm[1], nrm[0]))      # wall-perpendicular direction
    lean = np.sign(perp - 90)                          # rotate away from the body axis (90 deg)
    devs = np.sort(90 - rows.actual2nd_vs_1st_deg.to_numpy())
    for k, dv in enumerate(devs):
        th = np.deg2rad(perp + (1 if k % 2 == 0 else -1) * dv)
        e0, e1 = chord(half, g, np.array([np.cos(th), np.sin(th)]))
        ax.plot([e0[0], e1[0]], [e0[1], e1[1]], color=FAN, lw=0.35 * scale, alpha=0.6, zorder=3, solid_capstyle="butt")
    pm = 90 - rows.minplane_vs_1st_deg.mean()
    th = np.deg2rad(perp + lean * pm)
    e0, e1 = chord(half, g, np.array([np.cos(th), np.sin(th)]))
    ax.plot([e0[0], e1[0]], [e0[1], e1[1]], color=MINC, lw=1.1 * scale, zorder=4, solid_capstyle="butt")
    ax.add_patch(Circle(g, 0.022, color=INK, zorder=6))
    ax.add_patch(Polygon(P, closed=True, fc="none", ec=INK, lw=0.6 * scale, zorder=5))
    return pm, devs


print(f"1st wall tilt (routeA real-wall ring, median) {TILT1:.1f} deg, n={len(ROUTEA)}")
# preview, enlarged x4
fig, ax = plt.subplots(figsize=(5, 3.2))
ax.set_aspect("equal"); ax.axis("off")
for xc, kind in ((0, "epi"), (1.2, "hypo")):
    pm, devs = icon(ax, xc, 0, kind, scale=3.0)
    ax.text(xc, -0.62, f"{'Epibasal' if kind == 'epi' else 'Hypobasal'}\nideal {90 - pm:.1f}° to 1st wall\n"
            f"actual median {90 - np.median(devs):.1f}°", ha="center", va="top", fontsize=7, family="Times New Roman")
    print(kind, f"ideal tilt from wall-perp {pm:.1f}  actual median {np.median(devs):.1f}  n={len(devs)}")
ax.set_xlim(-0.6, 1.8); ax.set_ylim(-0.95, 0.5)
fig.savefig(D / "Fig4d_icons_v4_tilted_preview.png", dpi=400, bbox_inches="tight", transparent=False, facecolor="white")

# same size as v3 (0.85 cm tall), standalone for PPT
W, H = 3.0, 1.2
fig = plt.figure(figsize=(W / 2.54, H / 2.54)); fig.patch.set_alpha(0)
ax = fig.add_axes([0, 0, 1, 1]); ax.patch.set_alpha(0); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.set_aspect("equal"); ax.axis("off")
icon(ax, 0.75, 0.6, "epi"); icon(ax, 2.25, 0.6, "hypo")
fig.savefig(D / "Fig4d_icons_v4_tilted_forPPT.svg", transparent=True)

# full Fig4 page (16.9 x 22.58 cm), icons at the centres of the v3 epi/hypo side icons in Fig4_assembled_editable.pptx
W, H = 16.9, 22.58
fig = plt.figure(figsize=(W / 2.54, H / 2.54)); fig.patch.set_alpha(0)
ax = fig.add_axes([0, 0, 1, 1]); ax.patch.set_alpha(0); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.set_aspect("equal"); ax.axis("off")
icon(ax, 6.94, H - 14.785, "epi"); icon(ax, 11.89, H - 14.785, "hypo")
fig.savefig(D / "Fig4d_icons_v4_tilted_page_forPPT.svg", transparent=True)
print("saved")
