"""Supplementary figure: other mother-cell shape parameters vs inner-cell formation (Marchantia 4th division),
styled as Fig. 5 (b)-(e): Times New Roman 8 pt, Marchantia orange, dashed = no inner cell, solid = inner cell formed,
KDE bw.nrd0 without reflection, median lines, and an icon row under each panel (grey Fig. 3e-style mother cell,
low value -> high value, arrow between). 2026-11-04.

Data (read only): outputs/marchantia_mother_cell_shape_analysis/all_79_events.csv, generation-4 events only (n = 78),
exactly as Fig. 5e. Parameters from marchantia-shape-angle/extract_features.py.
(a) relative outer-surface area, (b) radial depth-to-width ratio, (c) mother-cell elongation,
(d) outer-surface curvature: density by outcome, 2 x 2. Inner-tip taper dropped (not significant).
Icons are schematic: the Fig. 3e pyramid (tetra_icon.py) deformed to the 10th / 90th percentile of each parameter
(see ICONS), outer surface shaded where it is the measured quantity. They are not measured cells.
Outputs: FigS_shape_draft.png / .pdf / .svg in this folder.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch
import shape_icons

D = Path(__file__).resolve().parent
FS = 8
mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman"], "font.size": FS, "axes.labelsize": FS,
    "xtick.labelsize": FS, "ytick.labelsize": FS, "legend.fontsize": FS, "axes.linewidth": 0.8,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8, "xtick.major.size": 3, "ytick.major.size": 3,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})
MP = "#D9700E"
DASH = (0, (3, 1.6))
SHAPE = pd.read_csv(Path(r"<local>/all_79_events.csv"))
SHAPE = SHAPE[SHAPE.generation == 4]
INNER = SHAPE.outcome == "inner cell formed"
OUTC = [("no inner cell", "No inner cell", DASH), ("inner cell formed", "Inner cell formed", "-")]


def nrd0(x):
    x = np.asarray(x, float)
    s = min(np.std(x, ddof=1), np.subtract(*np.percentile(x, [75, 25])) / 1.34)
    return 0.9 * s * len(x) ** -0.2


def kde(x, grid):
    x = np.asarray(x, float); h = nrd0(x)
    return np.exp(-0.5 * ((grid[:, None] - x[None, :]) / h) ** 2).sum(1) / (len(x) * h * np.sqrt(2 * np.pi))


AW, AH = 6.75, 2.9                                    # axis size as Fig. 5 (b)-(e)
ROWS = [0.95, 6.95]
SLOTS = [(1.45, ROWS[0]), (9.85, ROWS[0]), (1.45, ROWS[1]), (9.85, ROWS[1])]
ICON, ICON_DY = 1.0, 3.9                              # icon row 3.9 cm below the axis top, as Fig. 5
W, H = 16.9, ROWS[1] + ICON_DY + ICON + 0.3
CM = 1 / 2.54
fig = plt.figure(figsize=(W * CM, H * CM))


def axcm(x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def head(x, y, let, s):
    fig.text((x - 1.35) / W, 1 - (y - 0.45) / H, f"({let})", fontweight="bold", va="top", ha="left")
    fig.text((x + AW / 2) / W, 1 - (y - 0.45) / H, s, fontweight="bold", va="top", ha="center")


def shape_icon(x, y, size, k, **cfg):
    """Same scale, line widths and tip height as the Fig. 5 icons (k unused, kept for the call signature)."""
    shape_icons.draw(shape_icons.axes_box(axcm, x + size / 2, y + size), **cfg)


# Icon deformation taken from the data (2026-11-04: earlier fixed factors looked exaggerated): the left and right
# icons show the 10th and 90th percentiles, r = value / median, applied to the Fig. 3e icon at constant volume:
# outer area ~ width^2 / V^(2/3) -> width x sqrt(r), length / r; depth-to-width -> width / sqrt(r), length x sqrt(r);
# elongation -> width x sqrt(r), length / sqrt(r); curvature -> bulge of the outer surface x r.
def _r(col, q):
    return SHAPE[col].quantile(q) / SHAPE[col].median()


def _cfg(let, q):
    r = _r({"a": "outer_area_norm", "b": "radial_aspect", "c": "volume_PCA_elongation", "d": "outer_normal_dispersion"}[let], q)
    return {"a": dict(sx=r ** 0.5, sy=1 / r, shade_top=True), "b": dict(sx=r ** -0.5, sy=r ** 0.5),
            "c": dict(sx=r ** 0.5, sy=r ** -0.5), "d": dict(dome=r, shade_top=True)}[let]


LABELS = {"a": ("Small", "Large"), "b": ("Shallow", "Deep"), "c": ("Compact", "Elongated"), "d": ("Flat", "Curved")}
ICONS = {let: ((_cfg(let, 0.1), l1), (_cfg(let, 0.9), l2)) for let, (l1, l2) in LABELS.items()}


K = None   # icons use the Fig. 5 scale (shape_icons.K_FIG5)


def icon_row(x0, y, let):
    (k1, t1), (k2, t2) = ICONS[let]
    lx, rx_ = x0 - 0.2, x0 + AW - ICON + 0.1
    shape_icon(lx, y, ICON, K, **k1); shape_icon(rx_, y, ICON, K, **k2)
    yc = 1 - (y + ICON / 2) / H
    t_left = fig.text((lx + ICON + 0.1) / W, yc, t1, va="center", ha="left")
    t_right = fig.text((rx_ - 0.1) / W, yc, t2, va="center", ha="right")
    fig.canvas.draw()
    inv = fig.transFigure.inverted()
    xa = inv.transform(t_left.get_window_extent())[1, 0] + 0.25 / W
    xb = inv.transform(t_right.get_window_extent())[0, 0] - 0.25 / W
    fig.add_artist(FancyArrowPatch((xa, yc), (xb, yc), transform=fig.transFigure, arrowstyle="-|>", mutation_scale=7, lw=0.8, color="#4D4D4D"))


# all panels as Fig. 5e densities (2026-11-04: no scatter, uniform format, 2 x 2, icons under each)
PANELS = [
    ("a", "Outer-surface area", "outer_area_norm", "Outer-surface area / V^(2/3)", (1.2, 3.8), [1.5, 2.0, 2.5, 3.0, 3.5]),
    ("b", "Radial depth-to-width ratio", "radial_aspect", "Inward length / outer diameter", (0.3, 1.5), [0.4, 0.8, 1.2]),
    ("c", "Mother-cell elongation", "volume_PCA_elongation", "Longest / shortest principal axis", (1.0, 3.3), [1.0, 1.5, 2.0, 2.5, 3.0]),
    ("d", "Outer-surface curvature", "outer_normal_dispersion", "1 \u2212 outer-surface normal coherence", (0.0, 0.65), [0.0, 0.2, 0.4, 0.6]),
]
for (let, ttl, col, xl, lim, ticks), (x0, y0) in zip(PANELS, SLOTS):
    head(x0, y0, let, ttl)
    ax = axcm(x0, y0, AW, AH)
    g = np.linspace(*lim, 400)
    for outc, lab, ls in OUTC:
        v = SHAPE.loc[SHAPE.outcome == outc, col].to_numpy()
        dd = kde(v, g)
        ax.fill_between(g, dd, color=MP, alpha=0.22 if ls == "-" else 0.10, lw=0)
        ax.plot(g, dd, color=MP, ls=ls, lw=1.2, label=lab)
        med = np.median(v)
        ax.plot([med, med], [0, kde(v, np.array([med]))[0]], color=MP, lw=0.8, ls=ls)
    ax.set_xlim(*lim); ax.set_xticks(ticks); ax.set_ylim(0, None)
    ax.set_xlabel(xl, labelpad=8); ax.set_ylabel("Count", labelpad=6)
    if let == "c":  # empty upper-right corner; in (b) the legend would sit on the no-inner peak
        ax.legend(loc="upper right", handlelength=1.8, borderaxespad=0.0)
    icon_row(x0, y0 + ICON_DY, let)

# text centres (page cm) for build_fig_ppt.ps1, as plot_fig5.py
import json
fig.canvas.draw()
rend = fig.canvas.get_renderer(); inv = fig.transFigure.inverted(); TP = []
for t in fig.findobj(lambda o: isinstance(o, mpl.text.Text)):
    if not t.get_visible() or not t.get_text().strip():
        continue
    b = inv.transform(t.get_window_extent(rend))
    if b[1, 0] < 0 or b[0, 0] > 1:
        continue
    lines = t.get_text().split(chr(10)); lh = (b[1, 1] - b[0, 1]) / len(lines)
    for i, ln in enumerate(lines):
        TP.append(dict(text=ln, cx=float(b[:, 0].mean() * W), cy=float((1 - (b[1, 1] - (i + 0.5) * lh)) * H)))
json.dump(TP, open(D / "FigS_shape_text_pos.json", "w", encoding="utf-8"), ensure_ascii=False, indent=0)
for ext in ("png", "pdf", "svg"):
    fig.savefig(D / f"FigS_shape_draft.{ext}", dpi=300)
print("saved", len(SHAPE), int(INNER.sum()))

# statistics for the legend: inner vs no inner cell, within-embryo permutation of outcome labels on within-embryo
# ranks (19999 draws, seed fixed), Holm over the five tested parameters (four plotted + inner-tip taper, n.s.);
# Mann-Whitney U (all cells independent) for reference. 2026-11-04.
from scipy.stats import mannwhitneyu
TESTED = [("Outer-surface area", "outer_area_norm"), ("Radial depth-to-width ratio", "radial_aspect"),
          ("Mother-cell elongation", "volume_PCA_elongation"), ("Outer-surface curvature", "outer_normal_dispersion"),
          ("Inner-tip taper (not plotted)", "taper_A85_A50")]
y = INNER.to_numpy(); grp = SHAPE.specimen.to_numpy(); idx = [np.where(grp == e)[0] for e in np.unique(grp)]
rng = np.random.default_rng(20261104); NP = 19999
rows = []
for name, col in TESTED:
    rk = SHAPE.groupby("specimen")[col].rank().to_numpy()
    obs = rk[y].mean() - rk[~y].mean(); cnt = 0
    for _ in range(NP):
        yy = y.copy()
        for ii in idx:
            yy[ii] = rng.permutation(yy[ii])
        cnt += abs(rk[yy].mean() - rk[~yy].mean()) >= abs(obs) - 1e-12
    v = SHAPE[col].to_numpy()
    rows.append(dict(parameter=name, column=col, n_inner=int(y.sum()), n_no_inner=int((~y).sum()),
                     median_inner=np.median(v[y]), median_no_inner=np.median(v[~y]),
                     p_mann_whitney=mannwhitneyu(v[y], v[~y]).pvalue, p_within_embryo_permutation=(cnt + 1) / (NP + 1)))
st = pd.DataFrame(rows)
o = np.argsort(st.p_within_embryo_permutation.to_numpy()); hp = np.empty(len(st)); run = 0
for k_, i_ in enumerate(o):
    run = max(run, min(1.0, (len(st) - k_) * st.p_within_embryo_permutation.iat[i_])); hp[i_] = run
st["p_permutation_holm"] = hp
st["embryos_with_both_outcomes"] = sum(1 for ii in idx if 0 < y[ii].sum() < len(ii))
st.to_csv(D / "FigS_shape_statistics.csv", index=False, float_format="%.6g")
print(st[["parameter", "median_inner", "median_no_inner", "p_permutation_holm"]].to_string())
