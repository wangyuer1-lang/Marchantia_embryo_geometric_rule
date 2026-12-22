"""Fig. 6: angular difference between observed and minimum-area division planes at the 16-cell stage,
decomposed about the inward axis u. Styled as Fig. 4d.

Data: ../data/fig5_scan_16cell.csv (scan_16cell.py; flat-plane scan, 37 x 37 directions).
(a) schematic: inward axis u, observed and minimum-area plane normals, polar angle θ, azimuthal angle φ
(b) Δθ, Δφ with candidate planes through the mother-cell centroid
(c) the same, candidate planes through the center of the observed division plane
Panel (a) is a draft: the published schematic and legend were finished in PowerPoint.
An earlier panel showing the area percentile among all orientations was removed from the final figure
(2026-12-03); the percentile_* columns of fig5_scan_16cell.csv are kept for reference.
Input paths are relative to this package (Fig6/code -> ../data, ../../Fig5/data, ../../shared/code).
"""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Ellipse, Arc, FancyArrowPatch, Circle
from matplotlib.lines import Line2D

D = Path(__file__).resolve().parent
PKG = D.parents[1]                                    # package root
sys.path.insert(0, str(PKG / "shared" / "code"))    # tetra_icon
FS = 8
mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman"], "font.size": FS, "axes.labelsize": FS,
    "xtick.labelsize": FS, "ytick.labelsize": FS, "legend.fontsize": FS, "axes.linewidth": 0.8,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8, "xtick.major.size": 3, "ytick.major.size": 3,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})
MP, AT, OBS, MIN = "#D9700E", "#009E73", "#595959", "#CC79A7"   # minimum-area: Okabe-Ito pink (2026-10-28)
EDGE, VIOLIN_FILL, VIOLIN_EDGE, PAIR = "#49434B", "#D9D9D9", "#737373", "#C8C8C8"
CONE_FILL, CONE_TOP = "#F9E3CE", "#FCEFE3"
GROUPS = [("MP_no", "Marchantia,\nno inner cell", MP, "o"), ("MP_inner", "Marchantia,\ninner cell formed", MP, "^"),
          ("AT_upper", "Arabidopsis\nupper tier", AT, "^")]   # AT_lower dropped 2026-10-28 (different shape class)
sc = pd.read_csv(D.parent / "data" / "fig5_scan_16cell.csv")

W, H = 16.9, 15.9                                    # final Fig. 6 slide: 16.9 x 15.9 cm
CM = 1 / 2.54
fig = plt.figure(figsize=(W * CM, H * CM))


def axcm(x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def letter(x, y, s):
    fig.text(x / W, 1 - y / H, f"({s})", fontweight="bold", va="top", ha="left")


def title(x, y, s):
    fig.text(x / W, 1 - y / H, s, fontweight="bold", va="top", ha="center")


def nrd0(x):
    s = min(np.std(x, ddof=1), np.subtract(*np.percentile(x, [75, 25])) / 1.34); return 0.9 * s * len(x) ** -0.2


def kde(x, g):
    h = nrd0(x); return np.exp(-0.5 * ((g[:, None] - x[None, :]) / h) ** 2).sum(1) / (len(x) * h * np.sqrt(2 * np.pi))




def parea(p):
    p = np.asarray(p); return 0.5 * abs(np.dot(p[:-1, 0], p[1:, 1]) - np.dot(p[1:, 0], p[:-1, 1]))


MP_L, AT_L = "#F9E3CE", "#D0ECE2"
# ------------------------------------------------------------------ (a) simulation schematic
letter(0.1, 0.2, "a"); title(W / 2, 0.2, "Minimum-area simulation at the 16-cell stage")
a = axcm(0.6, 0.75, 16.0, 4.0); a.set_xlim(-1.4, 14.6); a.set_ylim(-2.45, 1.55); a.set_aspect("equal"); a.axis("off")
import tetra_icon
AX_COL, CAND = "#41474D", "#8C8C8C"


LAB = {"centroid": "Through cell centroid", "wall": "Through plane center"}


def cell_with_pivot(x0, mode):
    n0 = len(a.patches)
    tip, g, P = tetra_icon.draw_rotated(a, x0, -1.5, 2.5, rot_deg=15, bulge=0.45, body=CONE_FILL, lw_out=0.8, lw_in=0.55)
    hull = a.patches[n0]
    c = np.array(g) + (np.array(tip) - np.array(g)) / 3            # C at 1/3 from the top face to the tip
    if mode == "wall":                                              # observed wall, shifted towards the tip
        # depth from data (2026-10-28: the wall was drawn far too deep): inner-cell walls lie 0.205 R inward of the
        # centroid (median radial_offset_R, events.csv) in cells 1.95 R deep (median inward_depth_R), i.e. ~0.105 of the
        # height below C, which sits at 1/3 here -> section at s = 0.44 (was 0.62)
        s = 0.5                                                     # "a little lower" than 1/3 + 0.105
        sec = np.array([p + s * (np.array(tip) - p) for p in P])
        a.add_patch(Polygon(sec, closed=True, facecolor=MP, edgecolor="none", alpha=0.85, zorder=2))   # behind the cell edges (front edge stays visible)
        vis = tetra_icon.draw_rotated.last_vis                      # same perspective as the cell: hidden edges dashed
        for (i, j), v in vis.items():
            a.plot(*np.vstack([sec[i], sec[j]]).T, color=EDGE, lw=0.5, ls="-" if v else (0, (2, 1.5)), zorder=3)
        pivot = sec.mean(0)
    else:
        pivot = c
    poly = hull.get_xy()
    for ang in (-35, -12, 12, 35):                                  # traces of candidate planes through the pivot,
        t = np.deg2rad(ang)                                         # cut at the cell outline (no clip paths: PPT drops them)
        v = np.array([np.cos(t), np.sin(t)])
        ts = []
        for e0, e1 in zip(poly[:-1], poly[1:]):
            M = np.c_[v, e0 - e1]
            if abs(np.linalg.det(M)) < 1e-12:
                continue
            tt, ss = np.linalg.solve(M, e0 - pivot)
            if 0 <= ss <= 1:
                ts.append(tt)
        ts = np.array(ts)
        t1, t2 = ts[ts < 0].max(), ts[ts > 0].min()
        a.plot([pivot[0] + t1 * v[0], pivot[0] + t2 * v[0]], [pivot[1] + t1 * v[1], pivot[1] + t2 * v[1]], color=CAND, lw=0.5, zorder=8)
    a.add_patch(Circle(c, 0.07, color="k", zorder=10))
    a.text(c[0] - 0.12, c[1] + 0.08, "C", style="italic", ha="right", zorder=10)
    if mode == "wall":
        a.add_patch(Circle(pivot, 0.07, facecolor="white", edgecolor="k", lw=0.6, zorder=10))
    xs_ = poly[:, 0]; a.text((xs_.min() + xs_.max()) / 2, -2.3, LAB[mode], ha="center", va="center")  # label centred under the cell
    return tip, g


tip, g = cell_with_pivot(0.0, "centroid")
# inward axis u, drawn like the Fig. 4a body axis (0.5 pt, open V head outside the cell)
d = np.array([tip[0] - g[0], tip[1] - g[1]]); d /= np.linalg.norm(d); nrm = np.array([-d[1], d[0]])
start = np.array(g) - d * 0.55; head = np.array(tip) + d * 0.35
a.plot([start[0], head[0]], [start[1], head[1]], color=AX_COL, lw=0.5, solid_capstyle="butt", zorder=20)
for sgn in (1, -1):
    base = head - 0.10 * d + sgn * 0.05 * nrm
    a.plot([base[0], head[0]], [base[1], head[1]], color=AX_COL, lw=0.5, solid_capstyle="round", zorder=20)
a.text(head[0] - 0.15, head[1] + 0.12, "u", style="italic", ha="right", va="center", zorder=20)
cell_with_pivot(3.3, "wall")
# polar angle about u
ox, oy, L = 7.0, 1.0, 2.2
a.plot([ox, ox], [oy, oy - 2.45], color="#888888", lw=0.7)
a.add_patch(FancyArrowPatch((ox, oy - 2.2), (ox, oy - 2.52), arrowstyle="-|>", mutation_scale=7, lw=0.7, color="#888888"))
a.text(ox - 0.12, oy - 2.35, "u", style="italic", ha="right", va="center")
for ang, col in [(14, OBS), (62, MIN)]:
    t = np.deg2rad(ang)
    a.add_patch(FancyArrowPatch((ox, oy), (ox + L * np.sin(t), oy - L * np.cos(t)), arrowstyle="-|>", mutation_scale=7, lw=1.1, color=col))
a.add_patch(Arc((ox, oy), 1.5, 1.5, theta1=270 + 14, theta2=270 + 62, color="k", lw=0.6))
b_ = np.deg2rad((14 + 62) / 2); a.text(ox + 1.0 * np.sin(b_), oy - 1.0 * np.cos(b_), "Δθ", style="italic", ha="center", va="center")   # on the bisector, just outside the arc
a.add_patch(Circle((ox, oy), 0.05, color="k", zorder=5))
a.text(ox + L * np.sin(np.deg2rad(62)) / 2, -2.3, "Polar angle", ha="center", va="center")
# azimuth, viewed along u
# viewed along u the cell is its domed triangular top face (as the cones on the left), apex at the centre
zx, zy, RT, BULGE, R = 11.9, -0.7, 1.5, 0.12, 0.85
V = [np.array([zx + RT * np.cos(np.deg2rad(q)), zy + RT * np.sin(np.deg2rad(q))]) for q in (90, 210, 330)]
tri = []
for v0, v1 in zip(V, V[1:] + V[:1]):
    e = v1 - v0; n = np.array([e[1], -e[0]]) / np.linalg.norm(e)        # outward normal (vertices run anticlockwise)
    tt = np.linspace(0, 1, 30)[:-1]
    tri += [v0 + e * k + n * BULGE * 4 * k * (1 - k) for k in tt]
a.add_patch(Polygon(tri, closed=True, facecolor=CONE_FILL, edgecolor=EDGE, lw=0.8, zorder=1))
for ang, col in [(25, OBS), (95, MIN)]:
    t = np.deg2rad(ang)
    a.add_patch(FancyArrowPatch((zx, zy), (zx + R * np.cos(t), zy + R * np.sin(t)), arrowstyle="-|>", mutation_scale=7, lw=1.1, color=col, zorder=3))
a.add_patch(Arc((zx, zy), 0.9, 0.9, theta1=25, theta2=95, color="k", lw=0.6, zorder=3))
b_ = np.deg2rad((25 + 95) / 2); a.text(zx + 0.68 * np.cos(b_), zy + 0.68 * np.sin(b_), "Δφ", style="italic", ha="center", va="center", zorder=6)   # on the bisector, inside the cell
a.add_patch(Circle((zx, zy), 0.06, color="#555555", zorder=5))  # apex / u axis
a.text(zx - 0.12, zy - 0.12, "u", style="italic", ha="right", va="top")
a.text(zx, -2.3, "Azimuthal angle (view along u)", ha="center", va="center")
fig.legend(handles=[Line2D([], [], color=CAND, lw=0.5, label="Candidate planes"),
                    Line2D([], [], ls="", marker="o", ms=4, mfc="k", mec="k", label="Cell centroid"),
                    Line2D([], [], ls="", marker="o", ms=4, mfc="white", mec="k", label="Plane center"),
                    Line2D([], [], color=OBS, lw=1.1, label="Observed normal"), Line2D([], [], color=MIN, lw=1.1, label="Minimum-area normal")],
           loc="upper center", bbox_to_anchor=(0.5, 1 - 0.55 / H), ncol=5, handlelength=1.6, columnspacing=1.4, handletextpad=0.4)


# ------------------------------------------------------------------ (b)(c) Δθ / Δφ, with one plane schematic per violin
# (2026-10-28, as Fig. 4d): icon at the violin's median, clear of the violin's width over the icon's height.
# The observed division planes are the SAME walls in (c) and (d); only the minimum-area plane changes (its candidates
# pivot on the cell centroid in (b), on the plane center in (c)). So in both panels:
#   grey = observed walls, through the wall centre (white dot; median radial + sideways offset from events.csv)
#     side view: at each group's observed polar angle θ_obs (fig5_scan_16cell.csv), opacity = KDE density of θ_obs
#     top view: one reference trace (φ has no absolute reference)
#   pink = minimum-area plane through the centroid (black dot, c) or the wall centre (d):
#     side view at the panel's median θ_min; top view: a pink fan at ± Δφ from the grey trace, opacity = the Δφ
#     violin's own KDE density (adaptive spacing, < 12 % of the peak omitted)
#   so the grey-pink angle is the Δθ / Δφ of the violin. Fill: Marchantia / Arabidopsis light colours.
ICON_H, GAP = 0.85, 0.12                                  # icon height and clearance (page cm)
EV = pd.read_csv(PKG / "Fig5" / "data" / "5d_events" / "events.csv")   # radial offset of the wall (Fig. 5d), for the (c) plane-center dot
# side-view mother cell with the proportions of the cones in (a) (2026-10-28: the first, taller cone was too deep)
CONE_P = np.r_[np.c_[0.95 * np.linspace(-1, 1, 40), 0.35 + 0.22 * (1 - np.linspace(-1, 1, 40) ** 2)], [[0.0, -1.0]]]
_a2 = 0.5 * (CONE_P[:, 0] * np.roll(CONE_P[:, 1], -1) - np.roll(CONE_P[:, 0], -1) * CONE_P[:, 1])
CONE_C = np.array([((CONE_P[:, 0] + np.roll(CONE_P[:, 0], -1)) * _a2).sum(), ((CONE_P[:, 1] + np.roll(CONE_P[:, 1], -1)) * _a2).sum()]) / (3 * _a2.sum())
CONE_W = np.array([0.0, 0.45 - 0.62 * 1.45])             # wall centre: 0.62 of the way from the top face (y ~0.45) to the tip, as in (a)
_t = np.linspace(0, 2 * np.pi, 3, endpoint=False) + np.pi / 2
TOP_P = []
for v0, v1 in zip(np.c_[np.cos(_t), np.sin(_t)], np.roll(np.c_[np.cos(_t), np.sin(_t)], -1, 0)):
    e = v1 - v0; nrm_ = np.array([e[1], -e[0]]) / np.linalg.norm(e)
    TOP_P += [v0 + e * k + nrm_ * 0.12 * 4 * k * (1 - k) for k in np.linspace(0, 1, 30)[:-1]]
TOP_P = np.array(TOP_P)


def chord_(P, p, v):
    out = []
    for sg in (1, -1):
        best = np.inf
        for q0, q1 in zip(P, np.roll(P, -1, 0)):
            e = q1 - q0; M = np.array([[sg * v[0], -e[0]], [sg * v[1], -e[1]]])
            if abs(np.linalg.det(M)) < 1e-12:
                continue
            t_, w_ = np.linalg.solve(M, q0 - p)
            if t_ > 1e-9 and -1e-9 <= w_ <= 1 + 1e-9:
                best = min(best, t_)
        out.append(p + sg * best * v)
    return out


# mother-cell depth per group (median inward depth / R; marchantia_vs_arabidopsis_upper_tier_analysis/primary_events.csv)
_PE = pd.read_csv(D.parent / "data" / "arabidopsis_upper_tier_events" / "primary_events.csv")
DEPTH = {"MP_no": float(_PE.loc[(_PE.species == "Marchantia") & (_PE.n_inner_daughters == 0), "inward_depth_R"].median()),
         "MP_inner": float(_PE.loc[(_PE.species == "Marchantia") & (_PE.n_inner_daughters > 0), "inward_depth_R"].median()),
         "AT_upper": float(_PE.loc[_PE.species == "Arabidopsis", "inward_depth_R"].median())}
ICON_SIDE_W, ICON_SIDE_H = 3.5, 2.3                     # common axes box (units of R) so cell proportions compare across groups


def cone_side(depth):
    """Side view of a mother cell, units of R (radius of the sphere of equal volume), tip at the origin, outer face up.
    Height = measured inward depth; base half-width from equal volume with a cone, V = pi r^2 h / 3 = 4 pi / 3."""
    r = np.sqrt(4.0 / depth); t = np.linspace(-1, 1, 41)
    top = np.c_[r * t, depth + 0.12 * r * (1 - t ** 2)]
    return np.r_[top, [[0.0, 0.0]]], np.array([0.0, 0.75 * depth])   # solid-cone centroid: 3/4 of the height from the tip


def plane_icon(fig_box, kind, pivot_kind, fill, off_R, tobs, tmin, dens, depth):
    """One pink minimum-area plane; grey = measured planes.
    side: grey fan from the measured polar angles θ_obs (same walls in c and d), pink at the panel's median θ_min.
    top:  pink trace as reference, grey fan at ± Δφ with opacity = this violin's density."""
    a = fig.add_axes(fig_box); a.axis("off"); a.set_aspect("equal")
    if kind == "side":
        P, cen = cone_side(depth); a.set_xlim(-ICON_SIDE_W / 2, ICON_SIDE_W / 2); a.set_ylim(-0.05, ICON_SIDE_H - 0.05)
        wc = cen - np.array([0.0, off_R[0] if abs(off_R[0]) >= 0.03 else 0.0])      # inward offset only; ~0 -> 0
    else:                                                          # view along u: an inward offset does not show
        P, cen = TOP_P, np.zeros(2); a.set_xlim(-1.1, 1.1); a.set_ylim(-0.75, 1.15)
        wc = cen
    piv = cen if pivot_kind == "C" else wc
    a.add_patch(Polygon(P, closed=True, facecolor=fill, edgecolor="none", zorder=1))
    def line(p0, deg, **k):
        th = np.deg2rad(deg); e0, e1 = chord_(P, p0, np.array([np.cos(th), np.sin(th)]))
        a.plot([e0[0], e1[0]], [e0[1], e1[1]], solid_capstyle="butt", **k)
    # grey: ONE line per measured cell (2026-10-28: real data, not a smoothed density), at the pink plane ± that
    # cell's own angle difference (Δθ in side view, Δφ in top view, this panel). The difference has no sign, so cells
    # are sorted by it and assigned alternately to the two sides. Uniform colour: the number of lines = n.
    if kind == "side":
        # side view (2026-10-28): ONE band of measured walls = each cell's own θ_obs (tilt from horizontal), drawn
        # as t or 180 - t alternately (unsigned), so walls of the same orientation form a single band instead of two
        # mirror-image bands at pink ± Δθ; pink drawn a little more upright for the anticlinal groups (θ_min > 45°)
        inner = abs(depth - DEPTH["MP_no"]) > 1e-9           # inner-cell groups: every wall cut off an inner cell
        def cuts_tip(deg):                                     # chord ends on the two slanted faces, below the top
            th = np.deg2rad(deg); e0, e1 = chord_(P, wc, np.array([np.cos(th), np.sin(th)]))
            return max(e0[1], e1[1]) <= depth - 0.12   # clearly below the top corners
        for k, t_ in enumerate(np.sort(np.asarray(tobs, float))):
            # the median-shaped icon is shallower than some real cells: a steep measured wall (one Marchantia cell,
            # θ_obs 36.8°) would exit through the top face here and look like an outer-only division. Draw it at the
            # steepest angle that still cuts off the tip, so the icon keeps the real outcome (2026-10-28).
            while inner and t_ > 0 and not cuts_tip(t_):
                t_ -= 0.5
            line(wc, t_ if k % 2 == 0 else 180.0 - t_, color="#6E6E6E", lw=0.35, alpha=0.55, zorder=3)
        line(piv, tmin if tmin < 45 else 82.0, color=MIN, lw=1.2, zorder=4)
    else:
        for k, dv in enumerate(np.sort(np.asarray(dens, float))):
            line(wc, (1 if k % 2 == 0 else -1) * dv, color="#6E6E6E", lw=0.35, alpha=0.55, zorder=3)
        line(piv, 0.0, color=MIN, lw=1.2, zorder=4)
    a.add_patch(Polygon(P, closed=True, facecolor="none", edgecolor=EDGE, lw=0.6, zorder=5))
    r_ = 0.09 if kind == "side" else 0.09
    if kind == "side" and abs(off_R[0]) >= 0.03:
        a.add_patch(Circle(cen, r_, facecolor="k", edgecolor="k", lw=0.5, zorder=6))
        a.add_patch(Circle(wc, r_, facecolor="white", edgecolor="k", lw=0.5, zorder=7))
    else:
        a.add_patch(Circle(piv, r_, facecolor="k" if pivot_kind == "C" else "white", edgecolor="k", lw=0.5, zorder=7))


def panel(y0, let, ttl, tag):
    letter(0.1, y0 - 0.45, let); title(W / 2, y0 - 0.45, ttl)
    AXW, AXH, XL = 15.3, 3.2, (-1.4, 9.2)               # x range widened at both ends for the outer icons
    ax = axcm(1.45, y0, AXW, AXH)
    ux, uy = AXW / (XL[1] - XL[0]), AXH / 92             # cm per data unit
    rng = np.random.default_rng(0)
    xt, xl, icons = [], [], []
    for gi, (g, lab, c, mk) in enumerate(GROUPS):
        s = sc[sc.group == g]
        pos = [gi * 3.4, gi * 3.4 + 1.0]
        vals = [s[f"{tag}_dtheta"].to_numpy(), s[f"{tag}_dphi"].to_numpy()]
        jit = rng.uniform(-0.08, 0.08, (2, len(s)))
        for k in range(len(s)):
            ax.plot([pos[0] + jit[0, k], pos[1] + jit[1, k]], [vals[0][k], vals[1][k]], color=PAIR, lw=0.5, zorder=1)
        for side, (p, v, j) in enumerate(zip(pos, vals, jit)):
            gg = np.linspace(v.min(), v.max(), 200); dn = kde(v, gg); dn = dn / dn.max(); dd = dn * 0.36
            ax.fill_betweenx(gg, p - dd, p + dd, facecolor=VIOLIN_FILL, edgecolor=VIOLIN_EDGE, lw=0.8, zorder=0)
            q1, med, q3 = np.percentile(v, [25, 50, 75]); iqr = q3 - q1
            lo, hi = v[v >= q1 - 1.5 * iqr].min(), v[v <= q3 + 1.5 * iqr].max()
            ax.plot([p, p], [lo, q1], color="k", lw=0.8, zorder=3); ax.plot([p, p], [q3, hi], color="k", lw=0.8, zorder=3)
            ax.add_patch(plt.Rectangle((p - 0.09, q1), 0.18, q3 - q1, facecolor="white", edgecolor="k", lw=0.9, zorder=3))
            ax.plot([p - 0.09, p + 0.09], [med, med], color="k", lw=1.4, zorder=4, solid_capstyle="butt")
            ax.scatter(p + j, v, s=9 if mk == "o" else 11, color=c, lw=0, zorder=5, marker=mk)
            # icon placement
            hh = ICON_H / 2 / uy                         # icon half-height in degrees
            yc = min(max(med, hh), 92 - hh)
            m = (gg >= yc - hh) & (gg <= yc + hh); wmax = 0.36 * (dn[m].max() if m.any() else 0)
            kind = "side" if side == 0 else "top"
            iw = ICON_H * (ICON_SIDE_W / ICON_SIDE_H if kind == "side" else 2.2 / 1.9)   # icon width (cm) from its axes limits
            xc = p - wmax - (GAP + iw / 2) / ux if side == 0 else p + wmax + (GAP + iw / 2) / ux
            e_ = EV.loc[EV.group == g]
            off = (float(np.median(e_.radial_offset_R)),
                   float(np.median(np.sqrt(np.clip(e_.wall_centroid_distance_R ** 2 - e_.radial_offset_R ** 2, 0, None)))))
            dens = lambda d, gg=gg, dn=dn, vmax=v.max(): float(np.interp(d, gg, dn, left=dn[0], right=0.0)) if d <= vmax else 0.0
            icons.append((xc, yc, iw, kind, "C" if tag == "centroid" else "W", MP_L if g.startswith("MP") else AT_L, off,
                          s[f"{tag}_theta_obs"].to_numpy(), float(np.median(s[f"{tag}_theta_min"])), v, DEPTH[g]))   # v = this violin's values
        xt += pos; xl += ["Δθ", "Δφ"]
        ax.text(gi * 3.4 + 0.5, -19, lab, ha="center", va="top", linespacing=1.2)
    ax.set_xticks(xt, xl); ax.set_xlim(*XL)
    ax.set_ylim(0, 92); ax.set_yticks([0, 30, 60, 90]); ax.set_ylabel("Angle difference (°)", labelpad=6)
    if let == "b":
        ax.legend(handles=[Line2D([], [], ls="", marker="o", color="#6E6E6E", ms=4, label="no inner cell"),
                           Line2D([], [], ls="", marker="^", color="#6E6E6E", ms=4.5, label="inner cell formed")],
                  loc="upper left", bbox_to_anchor=(0.0, 1.06), ncol=2, handletextpad=0.3, columnspacing=1.2)
    for xc, yc, iw, kind, pk, fill, off, tobs, tmin, dphi_dens, dep in icons:
        xcm = 1.45 + (xc - XL[0]) * ux; ycm = y0 + AXH - yc * uy        # page cm, y down
        plane_icon([(xcm - iw / 2) / W, 1 - (ycm + ICON_H / 2) / H, iw / W, ICON_H / H], kind, pk, fill, off, tobs, tmin, dphi_dens, dep)


panel(11.6 - 5.85, "b", "Minimum-area plane through the cell centroid", "centroid")   # 5.85 cm: height of the removed panel
panel(16.95 - 5.85, "c", "Minimum-area plane through the plane center", "wallcentre")

fig.canvas.draw()  # text centres (page cm) for build_fig_ppt.ps1
rend = fig.canvas.get_renderer(); inv = fig.transFigure.inverted(); TP = []
for t in fig.findobj(lambda o: isinstance(o, mpl.text.Text)):
    if not t.get_visible() or not t.get_text().strip():
        continue
    b = inv.transform(t.get_window_extent(rend))
    if b[1, 0] < 0 or b[0, 0] > 1:
        continue
    lines = t.get_text().split(chr(10)); lh = (b[1, 1] - b[0, 1]) / len(lines)  # PPT splits multi-line text into one box per line
    for i, ln in enumerate(lines):
        TP.append(dict(text=ln, cx=float(b[:, 0].mean() * W), cy=float((1 - (b[1, 1] - (i + 0.5) * lh)) * H)))
json.dump(TP, open(D / "Fig6_text_pos.json", "w", encoding="utf-8"), ensure_ascii=False, indent=0)
fig.savefig(D / "Fig6_draft.png", dpi=300)
fig.savefig(D / "Fig6_draft.svg")
print("saved")
