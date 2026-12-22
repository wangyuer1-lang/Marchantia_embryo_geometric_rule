"""Fig. 6: geometry of 16-cell division walls (former Fig. 5b-e, relettered a-d), styled as Figs 1-4.

Palette taken from Fig. 3: Marchantia #D9700E on #F9E3CE, Arabidopsis #009E73 on #D0ECE2,
violins #D9D9D9 / #737373, outlines #49434B. Marker code as Fig. 3e: circle = no inner cell,
triangle = inner cell formed. Arabidopsis: upper tier only (2026-10-28: lower-tier mother cells are a
different shape class and are not discussed together; dropped from every data panel).

(a) longitudinal sections, body axis vertical (sections.py)
(b) wall nonplanarity and wall-centroid distance, densities as Fig. 4b,c (KDE bw.nrd0, reflected at 0)
(c) area percentile, plane through mother-cell centroid (Cell C) vs division-wall centroid (Wall C)
(d) offset schematic + density of signed radial offset
Data (read only): outputs/Fig5_inner_outer_reanalysis_20261007/events.csv, simulation_events.csv
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle, Ellipse, FancyArrowPatch
from matplotlib.lines import Line2D
import tetra_icon  # Fig. 3e-style mother-cell icon
import shape_icons  # wall-free shape icons, (e)

D = Path(__file__).resolve().parent
SRC = Path(r"<local>/Fig5_inner_outer_reanalysis_20261007")
FS = 8
mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman"], "font.size": FS, "axes.labelsize": FS,
    "xtick.labelsize": FS, "ytick.labelsize": FS, "legend.fontsize": FS, "axes.linewidth": 0.8,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8, "xtick.major.size": 3, "ytick.major.size": 3,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})
MP, MP_L, AT, AT_L = "#D9700E", "#F9E3CE", "#009E73", "#D0ECE2"
EDGE, VIOLIN_FILL, VIOLIN_EDGE, PAIR = "#49434B", "#D9D9D9", "#737373", "#C8C8C8"
GROUPS = [  # key, events filter, label, colour, line style, marker
    ("MP_no", ["MP_no"], "Marchantia, no inner cell", MP, (0, (3, 1.6)), "o"),
    ("MP_inner", ["MP_inner"], "Marchantia, inner cell formed", MP, "-", "^"),
    ("AT_upper", ["AT_upper"], "Arabidopsis upper tier", AT, "-", "^"),
    # ("AT_lower", ...) dropped 2026-10-28: lower-tier mother cells are a different shape class
]
WM = pd.read_csv(Path(__file__).resolve().parent / "fig5_wall_metrics_16cell.csv")  # compute_16cell_metrics.py

W, H = 16.9, 17.95
CM = 1 / 2.54
fig = plt.figure(figsize=(W * CM, H * CM))


def axcm(x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def letter(x, y, s):
    fig.text(x / W, 1 - y / H, f"({s})", fontweight="bold", va="top", ha="left")


def title(x, y, s):
    fig.text(x / W, 1 - y / H, s, fontweight="bold", va="top", ha="center")


def nrd0(x):
    x = np.asarray(x, float)
    s = min(np.std(x, ddof=1), np.subtract(*np.percentile(x, [75, 25])) / 1.34)
    return 0.9 * s * len(x) ** -0.2


def kde(x, grid, reflect=True):
    x = np.asarray(x, float); h = nrd0(x)
    k = lambda g: np.exp(-0.5 * ((g[:, None] - x[None, :]) / h) ** 2).sum(1) / (len(x) * h * np.sqrt(2 * np.pi))
    return k(grid) + (k(-grid) if reflect else 0)


def parea(p):
    p = np.asarray(p); return 0.5 * abs(np.dot(p[:-1, 0], p[1:, 1]) - np.dot(p[1:, 0], p[:-1, 1]))


ev = pd.read_csv(SRC / "events.csv")
sim = pd.read_csv(SRC / "simulation_events.csv")
sim["G"] = sim.plot_group

# ------------------------------------------------------------------ (a) sections
letter(0.1, 0.2, "a"); title(W / 2, 0.2, "16-cell embryos, longitudinal sections")
# Arabidopsis: Col0_577, section rotated 60 deg about the body axis (chosen from at_section_candidates.py)
items = [("At_577", "8 inner cells"), ("Mp_f21", "0 inner cells"), ("Mp_f17", "1 inner cell"), ("Mp_f15", "4 inner cells")]
xs = [0.9, 5.0, 8.7, 12.4]
for (key, lab), x0 in zip(items, xs):
    d = json.load(open(D / f"section_{key}.json")); inner = set(d["inner"])
    a = axcm(x0, 1.0, 3.3, 3.3); a.axis("off"); a.set_aspect("equal")
    sp_dark, sp_light = (AT, AT_L) if key.startswith("At") else (MP, MP_L)
    allp = [p for ps in d["polys"].values() for p in ps]; amax = max(parea(p) for p in allp)
    for c, ps in d["polys"].items():
        for p in ps:
            if parea(p) < 0.02 * amax:
                continue  # slivers where duplicated wall surfaces touch
            a.add_patch(Polygon(p, closed=True, facecolor=sp_dark if int(c) in inner else sp_light, edgecolor=EDGE, lw=0.6))
    pts = np.vstack(allp); cx, cy = (pts.max(0) + pts.min(0)) / 2; r = (pts.max(0) - pts.min(0)).max() / 2 * 1.04
    a.set_xlim(cx - r, cx + r); a.set_ylim(cy - r, cy + r)
    fig.text((x0 + 1.65) / W, 1 - 4.45 / H, lab, ha="center", va="top")
fig.text((xs[0] + 1.65) / W, 1 - 0.65 / H, "Arabidopsis", ha="center", va="top", style="italic")
fig.text((xs[1] + xs[3] + 3.3) / 2 / W, 1 - 0.65 / H, "Marchantia", ha="center", va="top", style="italic")
fig.add_artist(Line2D([4.6 / W] * 2, [1 - 1.0 / H, 1 - 4.6 / H], color="#BBBBBB", lw=0.6))
fig.text((xs[0] - 0.05) / W, 1 - 1.05 / H, "Upper tier", ha="right", va="top", color="#444", rotation=90)
fig.text((xs[0] - 0.05) / W, 1 - 4.25 / H, "Lower tier", ha="right", va="bottom", color="#444", rotation=90)
fig.text((xs[1] - 0.05) / W, 1 - 1.05 / H, "Hypobasal", ha="right", va="top", color="#444", rotation=90)
fig.text((xs[1] - 0.05) / W, 1 - 4.25 / H, "Epibasal", ha="right", va="bottom", color="#444", rotation=90)
# colour key centred on the page: [Mp][At] Inner cell    [Mp][At] Outer cell
key_t = [fig.text(0, 1 - 4.95 / H, t, va="center") for t in ("Inner cell", "Outer cell")]
fig.canvas.draw()
tw = [np.ptp(fig.transFigure.inverted().transform(t.get_window_extent())[:, 0]) * W for t in key_t]
item = [0.65 + 0.15 + w for w in tw]; gap = 1.0
kx = W / 2 - (sum(item) + gap) / 2
for i, (fc, fc2) in enumerate([(MP, AT), (MP_L, AT_L)]):
    for j, c_ in enumerate((fc, fc2)):
        fig.add_artist(plt.Rectangle(((kx + 0.35 * j) / W, 1 - 5.08 / H), 0.3 / W, 0.25 / H, transform=fig.transFigure, fc=c_, ec=EDGE, lw=0.5))
    key_t[i].set_x((kx + 0.8) / W)
    kx += item[i] + gap

# ------------------------------------------------------------------ (b)(c) densities, Fig. 4b,c style
ROWB = 6.05


def density(x0, col, xlabel, ttl, let, xmax, ticks, legend):
    letter(0.1 if let == "b" else 8.55, ROWB - 0.45, let)
    title(x0 + 3.45, ROWB - 0.45, ttl)
    ax = axcm(x0, ROWB, 6.9, 2.9)
    g = np.linspace(0, WM[col].max(), 400)  # like ggplot geom_density: every curve spans the full data range
    for key, src, lab, c, ls, mk in GROUPS:
        v = WM.loc[WM.group.isin(src), col].to_numpy()
        dd = kde(v, g)
        ax.fill_between(g, dd, color=c, alpha=0.22 if ls == "-" else 0.10, lw=0)
        ax.plot(g, dd, color=c, ls=ls, lw=1.2, label=lab)
        med = np.median(v)  # median: thin line up to the curve, same line style as its curve
        ax.plot([med, med], [0, kde(v, np.array([med]))[0]], color=c, lw=0.8, ls=ls)
    pad = 0.05 * xmax
    ax.set_xlim(-pad, xmax + pad); ax.set_xticks(ticks); ax.set_ylim(0, None)
    ax.spines["left"].set_position(("data", -pad))
    ax.set_xlabel(xlabel, labelpad=8); ax.set_ylabel("Count", labelpad=6)
    if legend:
        ax.legend(loc="upper right", handlelength=1.8, borderaxespad=0.0, bbox_to_anchor=(1.0, 1.0))


density(1.45, "mean_curvature", "Mean curvature of division wall", "Division-wall curvature", "b", 0.6,
        [0, 0.2, 0.4, 0.6], True)
density(9.85, "distance", "Centroid-to-division-plane distance", "Division-plane position", "c", 0.45,
        [0, 0.1, 0.2, 0.3, 0.4], False)

# icon row under (b)(c): same layout and grey style as Fig. 4b,c, but cone-shaped mother cells
ICON_FILL, ICON_EDGE, ICON_WALL, ICON_TOP = "#EEF0F3", "#3F3F3F", "#A9B0B9", "#F6F7F9"
CONE_TOP, CONE_APEX, CONE_RX, CONE_RY = 0.62, -0.95, 0.95, 0.22


def cone_icon(x, y, size, kind):
    """Mother-cell icon in the Fig. 3e style (tetra_icon.py), grey as the Fig. 4 icons."""
    a = axcm(x, y, size, size); a.set_xlim(-1, 1); a.set_ylim(-1.05, 0.95); a.set_aspect("equal"); a.axis("off")
    s_wall = {"flat": 0.45, "curved": 0.45, "on": 1 / 3, "off": 0.64, "out": 0.1, "in": 0.64}[kind]
    tetra_icon.draw(a, 0.02, -0.98, 1.5, body=ICON_FILL, wall=ICON_WALL, kind="curved" if kind == "curved" else "section",
                    s=s_wall, wave=0.07, show_c=kind in ("on", "off", "out", "in"), lw_out=0.75, lw_in=0.5,
                    c_point=tetra_icon.F + (tetra_icon.A - tetra_icon.F) / 3)  # C on the front edge, 1/3 of the way to the tip


ICON = 1.0


def icon_row(y, rows):
    for x0, (k1, t1), (k2, t2) in rows:
        lx, rx_ = x0 - 0.2, x0 + 6.9 - ICON + 0.1
        cone_icon(lx, y, ICON, k1); cone_icon(rx_, y, ICON, k2)
        yc = 1 - (y + ICON / 2) / H
        t_left = fig.text((lx + ICON + 0.1) / W, yc, t1, va="center", ha="left")
        t_right = fig.text((rx_ - 0.1) / W, yc, t2, va="center", ha="right")
        fig.canvas.draw()
        inv = fig.transFigure.inverted()
        xa = inv.transform(t_left.get_window_extent())[1, 0] + 0.25 / W
        xb = inv.transform(t_right.get_window_extent())[0, 0] - 0.25 / W
        fig.add_artist(FancyArrowPatch((xa, yc), (xb, yc), transform=fig.transFigure, arrowstyle="-|>", mutation_scale=7, lw=0.8, color="#4D4D4D"))


icon_row(ROWB + 3.9, [(1.45, ("flat", "Flat"), ("curved", "Curved")), (9.85, ("on", "On centroid"), ("off", "Off centroid"))])

# ------------------------------------------------------------------ (d) offset direction
ROWD = 12.0
letter(0.1, ROWD - 0.45, "d"); title(1.45 + 3.45, ROWD - 0.45, "Direction of wall displacement")
letter(8.55, ROWD - 0.45, "e"); title(9.85 + 3.45, ROWD - 0.45, "Mother-cell depth and inner-cell formation")


def cone(ax, x0, kind):
    """Fig. 3e-style mother cell (tetra_icon.py) in Marchantia colours."""
    size, y0 = 1.7, -1.25
    if kind == "through":  # the Fig. 3e icon (upper, anticlinal wall), reused as drawn
        c, tip = tetra_icon.draw_fig3_upper(ax, x0, y0, size)
        ax.add_patch(Circle(c, 0.045 * size, color="k", zorder=12))
        ax.text(c[0] - 0.1, c[1] + 0.04, "C", style="italic", ha="right", zorder=12)
        ax.text(tip[0], tip[1] - 0.12, "d ≈ 0", ha="center", va="top", style="italic")
        return
    else:
        s_in = 0.62
        T = tetra_icon.draw(ax, x0, y0, size, body=MP_L, wall=MP, tip_fill="#EDB98A", kind="section", s=s_in, show_c=True,
                            lw_out=0.8, lw_in=0.55)
        c = T(tetra_icon.C_THIRD)[0]; w = T(tetra_icon.G_TOP + s_in * (tetra_icon.A - tetra_icon.G_TOP))[0]
        ax.add_patch(FancyArrowPatch((c[0] + 0.06, c[1] - 0.07), (c[0] + 0.06, w[1] + 0.03), arrowstyle="-|>", mutation_scale=6, lw=0.7, color="k", zorder=12))
        ax.text(c[0] + 0.16, (c[1] + w[1]) / 2, "d > 0", style="italic", va="center", zorder=12)
        tip = T(tetra_icon.A)[0]
        ax.text(tip[0] + 0.32, tip[1] + 0.35, "Inner cell", va="center", ha="left")
    c = T(tetra_icon.C_THIRD)[0]
    ax.text(c[0] - 0.1, c[1] + 0.04, "C", style="italic", ha="right", zorder=12)


# (e): mother-cell inward depth (D/R) vs division-wall angle to the embryo surface, Marchantia 4th division
# data: outputs/marchantia_mother_cell_shape_analysis/all_79_events.csv (78 generation-4 events, as in the primary analysis)
SHAPE = pd.read_csv(Path(r"<local>/all_79_events.csv"))
SHAPE = SHAPE[SHAPE.generation == 4]
ax = axcm(9.85, ROWD, 6.9, 3.0)                    # density of D/R by outcome, same style as (b)-(d)
g = np.linspace(0.8, 3.4, 400)   # both curves reach ~0 inside the axis
for outc, lab, ls in [("no inner cell", "Marchantia, no inner cell", (0, (3, 1.6))),
                      ("inner cell formed", "Marchantia, inner cell formed", "-")]:
    v = SHAPE.loc[SHAPE.outcome == outc, "inward_depth_R"].to_numpy()
    dd = kde(v, g, reflect=False)
    ax.fill_between(g, dd, color=MP, alpha=0.22 if ls == "-" else 0.10, lw=0)
    ax.plot(g, dd, color=MP, ls=ls, lw=1.2, label=lab)
    med = np.median(v)
    ax.plot([med, med], [0, kde(v, np.array([med]), reflect=False)[0]], color=MP, lw=0.8, ls=ls)
ax.set_xlim(0.8, 3.4); ax.set_xticks([1.0, 1.5, 2.0, 2.5, 3.0]); ax.set_ylim(0, None)
ax.set_xlabel("Inward depth of mother cell / R", labelpad=8); ax.set_ylabel("Count", labelpad=6)
# no legend in (e): solid / dashed already defined in (b) (2026-11-04)


def _depth_cfg(q):
    """10th / 90th percentile of D/R (2026-11-04, as plot_figS_shape.py): r = value / median, constant volume:
    inward length x r, width / sqrt(r). Mother-cell shape only; the old icons also drew a division wall."""
    r = SHAPE.inward_depth_R.quantile(q) / SHAPE.inward_depth_R.median()
    return dict(sx=r ** -0.5, sy=r)  # no depth arrow: unclear (2026-11-04)


DEPTH_ICONS = {"shallow": _depth_cfg(0.1), "deep": _depth_cfg(0.9)}


def depth_icon(xc, yc_, size, kind):
    """Icon centred at page cm (xc, yc_): same scale, line widths and tip height as the (b)-(d) icons (2026-11-04)."""
    shape_icons.draw(shape_icons.axes_box(axcm, xc, yc_ + size / 2), **DEPTH_ICONS[kind])


IW = ICON
ycm = ROWD + 4.2 + IW / 2                         # same row as the (d) icons
lx_c, rx_c = 9.85 - 0.2 + IW / 2, 9.85 + 6.9 - IW + 0.1 + IW / 2
depth_icon(lx_c, ycm, IW, "shallow"); depth_icon(rx_c, ycm, IW, "deep")
yc = 1 - ycm / H
t_left = fig.text((lx_c + IW / 2 + 0.2) / W, yc, "Shallow", va="center", ha="left")
t_right = fig.text((rx_c - IW / 2 - 0.1) / W, yc, "Deep", va="center", ha="right")
fig.canvas.draw()
inv = fig.transFigure.inverted()
xa = inv.transform(t_left.get_window_extent())[1, 0] + 0.25 / W
xb = inv.transform(t_right.get_window_extent())[0, 0] - 0.25 / W
fig.add_artist(FancyArrowPatch((xa, yc), (xb, yc), transform=fig.transFigure, arrowstyle="-|>", mutation_scale=7, lw=0.8, color="#4D4D4D"))


ax = axcm(1.45, ROWD, 6.9, 3.0)
grid = np.linspace(-0.3, 0.5, 500)
for key, src, lab, c, ls, mk in GROUPS:
    v = ev.loc[ev.group.isin(src), "radial_offset_R"].to_numpy()
    dd = kde(v, grid, reflect=False)
    ax.fill_between(grid, dd, color=c, alpha=0.22 if ls == "-" else 0.10, lw=0)
    ax.plot(grid, dd, color=c, ls=ls, lw=1.2, label=lab)
    med = np.median(v)  # median line, as in (b)(c)
    ax.plot([med, med], [0, kde(v, np.array([med]), reflect=False)[0]], color=c, lw=0.8, ls=ls)
ax.set_xlim(-0.3, 0.5); ax.set_ylim(0, None)   # same groups as (b): legend shown there only
ax.set_xlabel("Radial offset of wall / R  (+ inward)", labelpad=8); ax.set_ylabel("Count", labelpad=6)

# under (d): three icons placed at their x-axis positions (outward, on centroid, inward)
def x_of(v):  # data value on the (d) axis -> figure cm
    return 1.45 + 6.9 * (v + 0.3) / 0.8


ROW_I = ROWD + 4.2
cent = {}
for v, kind, lab in [(-0.2, "out", "Outward"), (0.0, "on", "On centroid"), (0.3, "in", "Inward")]:
    cx = {"out": 1.75, "on": x_of(0.0), "in": 7.6}[kind]     # outer icons spread beyond their x positions (2026-10-21)
    cone_icon(cx - ICON / 2, ROW_I, ICON, kind); cent[kind] = cx
    fig.text(cx / W, 1 - (ROW_I + ICON + 0.08) / H, lab, ha="center", va="top")
yc = 1 - (ROW_I + ICON / 2) / H
for a_, b_ in [(cent["on"] - ICON / 2 - 0.1, cent["out"] + ICON / 2 + 0.1), (cent["on"] + ICON / 2 + 0.1, cent["in"] - ICON / 2 - 0.1)]:
    fig.add_artist(FancyArrowPatch((a_ / W, yc), (b_ / W, yc), transform=fig.transFigure, arrowstyle="-|>", mutation_scale=7, lw=0.8, color="#4D4D4D"))

# text positions (page cm, box centre) for build_fig_ppt.ps1: PowerPoint's SVG import shifts centred text once
# its size is reset, so every text box is re-placed on its matplotlib centre after the build
fig.canvas.draw()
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
json.dump(TP, open(D / "Fig5_text_pos.json", "w", encoding="utf-8"), ensure_ascii=False, indent=0)
fig.savefig(D / "Fig5_draft.png", dpi=300)
fig.savefig(D / "Fig5_draft.pdf")
fig.savefig(D / "Fig5_draft.svg")
print("saved")
