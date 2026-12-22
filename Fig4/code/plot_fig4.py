"""Redraw Figure 4 (division-plane geometry vs. minimum-area plane) from source data.

Data sources (read-only):
  (b)(c)(d) division_plane_data_long.csv   (PCA_AXIS_COMPARISON/revise/test4)
  (e)       fig4d_data.xlsx                 (Osada_data/fig4d_equal_angle_percentile)
  (f)       fig4e_data.xlsx                 (Osada_data/fig4e_area_difference_beta)
Densities follow the original R script: Gaussian KDE, bw.nrd0, reflected at 0.

Note (2026-12-04): the two density panels drawn here (curvature, distance) use the values before
recomputation and are superseded. In the published figure they are Fig. 4b (curvature) and Fig. 4a (distance),
drawn from ../data/4ab_wall_metrics/fig4_wall_metrics_recomputed.csv by 4ab_wall_metrics/fig4_bc_curves.py and
fig4_bc_medians.py. Those old values are kept in ../data/4ab_wall_metrics/fig4ab_wall_metrics_before_recompute.csv;
division_plane_data_long.csv in this package holds only the angle columns used for Fig. 4d.
Violin / box / point style follows Fig. 2 and Fig. 3.
All text is plain Unicode (no mathtext) so it stays editable after SVG -> PPT shapes.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Arc, Circle, PathPatch, FancyArrowPatch, Polygon
from matplotlib.path import Path as MPath
from matplotlib.lines import Line2D

LONG = Path(r"<local>/division_plane_data_long.csv")
OSADA = Path(r"<local>/Osada_data")
OUT = Path(r"<local>/assembled_20261007")

FS = 8  # every text element is 8 pt (journal requirement)
mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman"],
    "font.size": FS, "axes.labelsize": FS, "xtick.labelsize": FS, "ytick.labelsize": FS,
    "legend.fontsize": FS, "axes.linewidth": 0.7, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.major.size": 2.8, "ytick.major.size": 2.8, "lines.linewidth": 1.0,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "svg.fonttype": "none", "legend.frameon": False,
})

GREY, EPI, HYPO, PURPLE = "#4D4D4D", "#E69F00", "#0072B2", "#7B4F9E"
LIGHT = "#BDBDBD"
VIOLIN_FILL, VIOLIN_EDGE, PAIR = "#D9D9D9", "#6E6E6E", "#C4C4C4"   # Fig. 2/3 violins
CELL_FILL, CELL_EDGE, WALL = "#EEF0F3", "#3F3F3F", "#A9B0B9"        # Fig. 3 cell schematics
GROUPS = [("2-cell", "2-cell", GREY), ("4-cell epibasal", "4-cell\nepibasal", EPI),
          ("4-cell hypobasal", "4-cell\nhypobasal", HYPO)]
IT = {"style": "italic"}

W, H = 16.9, 22.58  # cm; same slide size as Fig4_assembled_editable.pptx
CM = 1 / 2.54
fig = plt.figure(figsize=(W * CM, H * CM))


def axcm(x, y, w, h, **kw):
    """Axes placed by top-left corner in cm."""
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H], **kw)


def letter(x, y, s):
    fig.text(x / W, 1 - y / H, f"({s})", fontsize=FS, fontweight="bold", va="top", ha="left")


def title(x, y, s):
    fig.text(x / W, 1 - y / H, s, fontsize=FS, fontweight="bold", va="top", ha="center")


def nrd0(x):
    x = np.asarray(x, float)
    s = min(np.std(x, ddof=1), (np.subtract(*np.percentile(x, [75, 25]))) / 1.34)
    return 0.9 * s * len(x) ** -0.2


def kde0(x, grid):
    """Gaussian KDE (bw.nrd0) reflected at 0, as ggplot2 bounds = c(0, Inf)."""
    x = np.asarray(x, float); h = nrd0(x)
    k = lambda g: np.exp(-0.5 * ((g[:, None] - x[None, :]) / h) ** 2).sum(1) / (len(x) * h * np.sqrt(2 * np.pi))
    return k(grid) + k(-grid)


def arrow(ax, p0, p1, color, lw=1.1, ms=7):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=ms, color=color, lw=lw,
                                 shrinkA=0, shrinkB=0))


long = pd.read_csv(LONG)

# ------------------------------------------------------------------ (a) schematics
letter(0.1, 0.25, "a")
axa = axcm(0.3, 0.8, 16.4, 4.7)
axa.set_xlim(0, 16.4); axa.set_ylim(0, 4.7); axa.set_aspect("equal"); axa.axis("off")
title(2.95, 0.3, "Reference axis"); title(8.45, 0.3, "Angular difference"); title(14.0, 0.3, "Planes at matched α")
cell_kw = dict(facecolor=CELL_FILL, edgecolor=CELL_EDGE, lw=0.8)
t = np.linspace(0, 2 * np.pi, 200)

cx, cy = 1.55, 2.2
ex = 0.68 * np.cos(t) * (1 + 0.13 * np.sin(t)); ey = 1.0 * np.sin(t)
axa.add_patch(PathPatch(MPath(np.c_[cx + ex, cy + ey]), **cell_kw))
axa.plot([cx, cx], [cy - 1.25, cy + 1.0], color=GREY, lw=0.7)
arrow(axa, (cx, cy + 0.9), (cx, cy + 1.55), GREY, lw=0.7)
axa.text(cx + 0.12, cy + 1.42, "y", fontsize=FS, **IT)
axa.add_patch(Circle((cx, cy), 0.055, color="k", zorder=5))
axa.text(cx + 0.12, cy - 0.34, "C", fontsize=FS, **IT)
axa.text(cx, 0.4, "2-cell\nlong axis", ha="center", va="center", linespacing=1.25)

bx, by = 4.35, 1.3
ang = np.linspace(np.pi, 0, 80)
dome = np.r_[[[bx - 0.75, by]], np.c_[bx + 0.75 * np.cos(ang), by + 0.15 + 1.35 * np.sin(ang) ** 0.8], [[bx + 0.75, by]]]
axa.add_patch(PathPatch(MPath(dome), **cell_kw))
axa.add_patch(Ellipse((bx, by), 1.5, 0.28, facecolor=WALL, edgecolor=CELL_EDGE, lw=0.6, ls=(0, (2.5, 1.5))))
axa.plot([bx, bx], [by, by + 1.5], color=GREY, lw=0.7)
arrow(axa, (bx, by + 1.4), (bx, by + 2.45), GREY, lw=0.7)
axa.text(bx + 0.12, by + 2.32, "y", fontsize=FS, **IT)
axa.text(bx, 0.4, "4-cell\nnormal of first wall", ha="center", va="center", linespacing=1.25)

ox, oy, L = 6.35, 1.2, 2.1
axa.plot([ox, ox], [oy, oy + 2.45], color=LIGHT, lw=0.7)
axa.text(ox - 0.1, oy + 2.35, "y", ha="right", fontsize=FS, **IT)
for a_deg, col in [(17, PURPLE), (52, GREY)]:
    a = np.deg2rad(a_deg)
    arrow(axa, (ox, oy), (ox + L * np.sin(a), oy + L * np.cos(a)), col)
axa.add_patch(Arc((ox, oy), 1.5, 1.5, theta1=90 - 52, theta2=90 - 17, color="k", lw=0.6))
axa.text(ox + 0.95, oy + 1.0, "Δθ", fontsize=FS, **IT)
axa.add_patch(Circle((ox, oy), 0.045, color="k", zorder=5))
axa.text(ox + 0.85, 0.4, "Polar", ha="center", va="center")

zx, zy, R = 10.0, 2.35, 1.05
axa.add_patch(Circle((zx, zy), R, fill=False, color=LIGHT, lw=0.7))
axa.plot([zx - R - 0.2, zx + R + 0.2], [zy, zy], color=LIGHT, lw=0.6)
axa.plot([zx, zx], [zy - R - 0.2, zy + R + 0.2], color=LIGHT, lw=0.6)
axa.text(zx + R + 0.25, zy - 0.05, "x", va="center", fontsize=FS, **IT)
axa.text(zx + 0.1, zy + R + 0.2, "z", va="center", fontsize=FS, **IT)
for a_deg, col in [(38, PURPLE), (-28, GREY)]:
    a = np.deg2rad(a_deg)
    arrow(axa, (zx, zy), (zx + 0.95 * R * np.cos(a), zy + 0.95 * R * np.sin(a)), col)
axa.add_patch(Arc((zx, zy), 0.85, 0.85, theta1=-28, theta2=38, color="k", lw=0.6))
axa.text(zx + R + 0.15, zy + 0.55, "Δφ", fontsize=FS, **IT)
axa.add_patch(Circle((zx, zy), 0.045, color="k", zorder=5))
axa.text(zx, 0.4, "Azimuthal", ha="center", va="center")

kx, ky, top = 14.0, 1.2, 2.6
rx, ry = 1.25, 0.26
axa.add_patch(Ellipse((kx, ky + top), 2 * rx, 2 * ry, fill=False, color="#9E9E9E", lw=0.6, ls=(0, (3, 2))))
for ph in np.linspace(0, 2 * np.pi, 11)[:-1]:
    if abs(ph - 5.65) > 0.3:
        axa.plot([kx, kx + rx * np.cos(ph)], [ky, ky + top + ry * np.sin(ph)], color=LIGHT, lw=0.5, zorder=1)
arrow(axa, (kx, ky), (kx, ky + top + 0.45), PURPLE)
po = (kx + rx * np.cos(5.65), ky + top + ry * np.sin(5.65))
arrow(axa, (kx, ky), po, GREY)
aa = np.rad2deg(np.arctan2(po[1] - ky, po[0] - kx))
axa.add_patch(Arc((kx, ky), 1.2, 1.2, theta1=aa, theta2=90, color="k", lw=0.6))
axa.text(kx + 0.2, ky + 0.72, "α", fontsize=FS, **IT)
axa.add_patch(Circle((kx, ky), 0.045, color="k", zorder=5))
axa.text(kx, 0.4, "Area rank among planes\nat the same α, used in (e)", ha="center", va="center", linespacing=1.25)

axa.legend(handles=[Line2D([], [], color=GREY, lw=1.1, label="Observed plane normal"),
                    Line2D([], [], color=PURPLE, lw=1.1, label="Minimum-area plane normal")],
           loc="upper center", bbox_to_anchor=(8.45 / 16.4, 1.0), ncol=2, handlelength=1.8, columnspacing=2.0)

# ------------------------------------------------------------------ (b)(c) densities + cell schematics
ROW2 = 6.25
PH = 3.0
ICON = 1.15


def density_panel(x0, col, xlabel, ttl, let, xmax, xticks):
    letter(x0 - 1.35, ROW2 - 0.4, let); title(x0 + 3.45, ROW2 - 0.4, ttl)
    ax = axcm(x0, ROW2, 6.9, PH)
    grid = np.linspace(0, xmax, 400)
    for key, lab, c in GROUPS:
        v = long.loc[long.stage == key, col].to_numpy()
        g = grid[grid <= v.max() + 3 * nrd0(v)]
        d = kde0(v, g)
        ax.fill_between(g, d, color=c, alpha=0.14, lw=0)
        ax.plot(g, d, color=c, lw=1.1, label=f"{lab.replace(chr(10), ' ')} (n = {len(v)})")
        ax.plot([np.median(v)] * 2, [0, kde0(v, np.array([np.median(v)]))[0]], color=c, lw=0.7, ls=(0, (2, 1.5)))
    ax.set_xlim(0, xmax); ax.set_xticks(xticks); ax.set_ylim(0, None)
    ax.set_ylabel("Density", labelpad=9); ax.set_xlabel(xlabel, labelpad=3)
    ax.legend(loc="upper right", handlelength=1.6, borderaxespad=0.1)
    return ax


def cell_icon(x, y, kind, label):
    """Fig. 3-style cell schematic: sphere outline, division wall as a shaded surface."""
    a = axcm(x, y, ICON, ICON); a.set_xlim(-1.2, 1.2); a.set_ylim(-1.2, 1.2); a.set_aspect("equal"); a.axis("off")
    a.add_patch(Circle((0, 0), 1, facecolor=CELL_FILL, edgecolor=CELL_EDGE, lw=0.8, zorder=1))
    ry = 0.2
    if kind in ("flat", "centred", "off"):
        h = 0.58 if kind == "off" else 0.0
        r = np.sqrt(1 - h ** 2)
        a.add_patch(Ellipse((0, h), 2 * r, 2 * ry * r, facecolor=WALL, edgecolor="none", alpha=0.9, zorder=2))
        a.add_patch(Arc((0, h), 2 * r, 2 * ry * r, theta1=0, theta2=180, color=CELL_EDGE, lw=0.6, ls=(0, (2, 1.5)), zorder=3))
        a.add_patch(Arc((0, h), 2 * r, 2 * ry * r, theta1=180, theta2=360, color=CELL_EDGE, lw=0.8, zorder=3))
        if kind != "flat":
            a.add_patch(Circle((0, -0.1 if kind == "off" else 0), 0.075, color="k", zorder=6))
        if kind == "off":
            a.annotate("", (0.0, h - 0.1), (0.0, -0.1), zorder=7,
                       arrowprops=dict(arrowstyle="-|>", lw=0.6, color="k", shrinkA=2.5, shrinkB=0, mutation_scale=5))
            a.text(0.1, 0.12, "d", fontsize=FS, **IT, zorder=7, va="center")
    else:  # curved wall: bowl hanging from a rim
        h, r = 0.35, np.sqrt(1 - 0.35 ** 2)
        xx = np.linspace(-r, r, 80)
        bottom = h - 0.75 * (1 - (xx / r) ** 2)
        rim_front = h - ry * r * np.sqrt(np.clip(1 - (xx / r) ** 2, 0, 1))
        a.add_patch(Polygon(np.r_[np.c_[xx, bottom], np.c_[xx[::-1], (h + ry * r * np.sqrt(np.clip(1 - (xx[::-1] / r) ** 2, 0, 1)))]],
                            facecolor=WALL, edgecolor="none", alpha=0.9, zorder=2))
        a.plot(xx, bottom, color=CELL_EDGE, lw=0.8, zorder=3)
        a.add_patch(Arc((0, h), 2 * r, 2 * ry * r, theta1=0, theta2=180, color=CELL_EDGE, lw=0.6, ls=(0, (2, 1.5)), zorder=3))
        a.plot(xx, rim_front, color=CELL_EDGE, lw=0.6, ls=(0, (2, 1.5)), zorder=3)
    fig.text((x + ICON / 2) / W, 1 - (y + ICON + 0.05) / H, label, ha="center", va="top", fontsize=FS)


for x0, col, xl, ttl, let, xmax, ticks, kinds in [
        (1.45, "mean_curvature", "Mean curvature of division wall", "Division-wall curvature", "b",
         0.25, [0, 0.05, 0.10, 0.15, 0.20, 0.25], (("flat", "Flat"), ("curved", "Curved"))),
        (9.85, "distance", "Centroid-to-division-plane distance", "Division-plane position", "c",
         0.35, [0, 0.1, 0.2, 0.3], (("centred", "Through centroid"), ("off", "Off centroid")))]:
    density_panel(x0, col, xl, ttl, let, xmax, ticks)
    iy = ROW2 + PH + 0.95
    cell_icon(x0 + 0.25, iy, *kinds[0]); cell_icon(x0 + 6.9 - ICON - 0.25, iy, *kinds[1])
    a = axcm(x0 + 0.25 + ICON + 0.15, iy + ICON / 2 - 0.15, 6.9 - 2 * ICON - 0.8, 0.3); a.axis("off")
    a.set_xlim(0, 1); a.set_ylim(-1, 1)
    a.annotate("", (1, 0), (0, 0), arrowprops=dict(arrowstyle="-|>", lw=0.7, color=GREY, mutation_scale=7))

# ------------------------------------------------------------------ (d) delta theta / delta phi (Fig. 2/3 violin style)
ROW3 = 12.35
letter(0.1, ROW3 - 0.4, "d"); title(8.45, ROW3 - 0.4, "Angular difference from the minimum-area plane")
axd = axcm(1.45, ROW3, 15.3, 3.6)
rng = np.random.default_rng(0)
xt, xl = [], []
for gi, (key, lab, c) in enumerate(GROUPS):
    sub = long.loc[long.stage == key]
    pos = [gi * 3.0, gi * 3.0 + 1.0]
    jit = rng.uniform(-0.07, 0.07, (2, len(sub)))
    vals = [sub.theta_deg.to_numpy(), sub.phi_deg.to_numpy()]
    for k in range(len(sub)):
        axd.plot([pos[0] + jit[0, k], pos[1] + jit[1, k]], [vals[0][k], vals[1][k]], color=PAIR, lw=0.5, zorder=1)
    for p, v, j in zip(pos, vals, jit):
        g = np.linspace(v.min(), v.max(), 200)
        d = kde0(v, g); d = d / d.max() * 0.38
        axd.fill_betweenx(g, p - d, p + d, facecolor=VIOLIN_FILL, edgecolor=VIOLIN_EDGE, lw=0.7, zorder=0)
        q1, med, q3 = np.percentile(v, [25, 50, 75]); iqr = q3 - q1
        lo, hi = v[v >= q1 - 1.5 * iqr].min(), v[v <= q3 + 1.5 * iqr].max()
        axd.plot([p, p], [lo, q1], color="k", lw=0.7, zorder=3); axd.plot([p, p], [q3, hi], color="k", lw=0.7, zorder=3)
        axd.add_patch(plt.Rectangle((p - 0.09, q1), 0.18, q3 - q1, facecolor="white", edgecolor="k", lw=0.8, zorder=3))
        axd.plot([p - 0.09, p + 0.09], [med, med], color="k", lw=1.3, zorder=4, solid_capstyle="butt")
        axd.scatter(p + j, v, s=7, color=c, lw=0, zorder=5)
    xt += pos; xl += ["Δθ", "Δφ"]
    axd.text(gi * 3.0 + 0.5, -17, f"{lab.replace(chr(10), ' ')} (n = {len(sub)})", ha="center", va="top")
axd.set_xticks(xt, xl, style="italic"); axd.set_xlim(-0.6, 7.6)
axd.set_ylim(0, 92); axd.set_yticks([0, 15, 30, 45, 60, 75, 90]); axd.set_ylabel("Angle difference (°)", labelpad=9)

# ------------------------------------------------------------------ (e) area ranking ECDF
ROW4 = 17.55
letter(0.1, ROW4 - 0.4, "e"); title(4.9, ROW4 - 0.4, "Area rank at matched α")
axe = axcm(1.45, ROW4, 6.9, 3.9)
p4 = pd.read_excel(OSADA / "fig4d_equal_angle_percentile" / "fig4d_data.xlsx", sheet_name="data")
spec = [("2cell_centroid", "2-cell, centroid", GREY, "-"), ("2cell_nearest", "2-cell, near centroid", GREY, (0, (3, 1.6))),
        ("4cell_upper_centroid", "4-cell epibasal", EPI, "-"), ("4cell_lower_centroid", "4-cell hypobasal", HYPO, "-")]
axe.plot([0, 100], [0, 1], color="#A0A0A0", lw=0.7, ls=(0, (1.5, 1.5)), label="Uniform expectation")
for s, lab, c, ls in spec:
    v = np.sort(p4.loc[p4.series == s, "percentile"].to_numpy() * 100)
    axe.step(np.r_[0, v, 100], np.r_[0, np.arange(1, len(v) + 1) / len(v), 1], where="post", color=c, ls=ls, lw=1.1,
             label=f"{lab} (n = {len(v)})")
h, l = axe.get_legend_handles_labels()
axe.legend(h[1:] + h[:1], l[1:] + l[:1], loc="lower right", handlelength=1.8, borderaxespad=0.1)
axe.set_xlim(0, 100); axe.set_ylim(0, 1.02); axe.set_xticks([0, 20, 40, 60, 80, 100]); axe.set_yticks([0, 0.25, 0.5, 0.75, 1])
axe.set_xlabel("Area percentile at the same α (%)"); axe.set_ylabel("Cumulative fraction", labelpad=9)

# ------------------------------------------------------------------ (f) Boltzmann-type fit
letter(8.45, ROW4 - 0.4, "f"); title(13.3, ROW4 - 0.4, "Area-dependent model")
axf = axcm(9.85, ROW4, 6.9, 3.9)
p5 = pd.read_excel(OSADA / "fig4e_area_difference_beta" / "fig4e_data.xlsx", sheet_name="data")
fits = pd.read_excel(OSADA / "fig4e_area_difference_beta" / "fig4e_data.xlsx", sheet_name="fit")


def logistic_cdf(x, beta):
    F = lambda t: t - np.log1p(np.exp(beta * t)) / beta
    return (F(x) - F(0.0)) / (F(1.0) - F(0.0))


xm = np.linspace(0, 0.45, 500)  # draw only the visible range: PPT conversion drops clipping
for (_, f), c, lab in zip(fits.iterrows(), [GREY, PURPLE], ["2-cell", "4-cell"]):
    v = np.sort(p5.loc[p5.stage == f.stage, "delta"].to_numpy())
    y = np.arange(1, len(v) + 1) / len(v)
    axf.plot(xm, logistic_cdf(xm, f.beta), color=c, lw=1.2, label=f"{lab} (n = {len(v)}), β = {f.beta:.2f}")
    axf.scatter(v, y, s=8, facecolor="white", edgecolor=c, lw=0.6, zorder=3)
h, l = axf.get_legend_handles_labels()
h += [Line2D([], [], ls="", marker="o", ms=3.2, mfc="white", mec="k", mew=0.6), Line2D([], [], color="k", lw=1.2)]
l += ["Observed", "Model fit"]
axf.legend(h, l, loc="lower right", handlelength=1.8, borderaxespad=0.1)
axf.set_xlim(0, 0.45); axf.set_ylim(0, 1.02); axf.set_xticks([0, 0.1, 0.2, 0.3, 0.4]); axf.set_yticks([0, 0.25, 0.5, 0.75, 1])
axf.set_xlabel("Normalized area excess, Δ"); axf.set_ylabel("Cumulative fraction", labelpad=9)

for ext in ["pdf", "svg", "png"]:
    fig.savefig(OUT / f"Fig4_redraw_v2.{ext}", dpi=600 if ext == "png" else None)
print("saved")

# PowerPoint reads SVG "px" font sizes at 96 dpi (8px -> 6 pt); matplotlib means 72-dpi points.
svg = OUT / "Fig4_redraw_v2.svg"
import re
txt = re.sub(r"font-size: ([0-9.]+)px", r"font-size: \1pt", svg.read_text(encoding="utf-8"))
(OUT / "Fig4_redraw_v2_forPPT.svg").write_text(txt, encoding="utf-8")
