import csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": ["Times New Roman", "serif"], "font.size": 8, "svg.fonttype": "none", "pdf.fonttype": 42,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
COL = {"whole": "0.35", "epibasal": "#E69F00", "hypobasal": "#0072B2"}
rows = list(csv.DictReader(open("cross_section_2cell.csv")))
O = np.load("outlines.npy", allow_pickle=True).item()
def ratio(r, tag):
    a, b = float(r[f"{tag}_major_um"]), float(r[f"{tag}_minor_um"]); return max(a, b) / min(a, b)
R = {t: np.array([ratio(r, t) for r in rows]) for t in ("whole", "epibasal", "hypobasal")}
R["long"] = np.array([float(r["longitudinal_ratio"]) for r in rows])
fig = plt.figure(figsize=(169/25.4, 62/25.4))
gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.25], wspace=0.25, left=0.02, right=0.98, bottom=0.2, top=0.86)
# (a) all 29 whole-embryo cross-sections overlaid: centred, major axis horizontal, scaled to equal area
ax = fig.add_subplot(gs[0]); ax.set_aspect("equal"); ax.axis("off")
for r in rows:
    h = O[f"{r['embryo']}|whole"]; h = h - h.mean(0)
    w_, V = np.linalg.eigh(np.cov(h.T)); h = h @ V[:, ::-1]
    hh = np.vstack([h, h[:1]])
    area = 0.5 * abs(np.dot(hh[:-1, 0], hh[1:, 1]) - np.dot(hh[1:, 0], hh[:-1, 1]))
    hh = hh / np.sqrt(area / np.pi)
    ax.plot(hh[:, 0], hh[:, 1], color="0.35", lw=0.5, alpha=0.6)
t_ = np.linspace(0, 2*np.pi, 300); ax.plot(np.cos(t_), np.sin(t_), color="#b2182b", lw=0.9, ls="--")
ax.set_xlim(-1.35, 1.35); ax.set_ylim(-1.35, 1.25)
ax.text(0, -1.3, f"Whole-embryo cross-sections (n = {len(rows)}), scaled to equal area", ha="center", va="top")
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], color="0.35", lw=0.8, label="Individual embryo"), Line2D([], [], color="#b2182b", lw=0.9, ls="--", label="Circle")],
          loc="upper center", bbox_to_anchor=(0.5, 1.12), ncol=2, frameon=False, fontsize=7)
# (b) ratios
ax = fig.add_subplot(gs[1])
keys = ["whole", "epibasal", "hypobasal"]; labs = ["Whole\nembryo", "Epibasal\ncell", "Hypobasal\ncell"]
cs = ["0.35", COL["epibasal"], COL["hypobasal"]]
rng = np.random.default_rng(1)
for k, (key, c) in enumerate(zip(keys, cs)):
    v = R[key]
    ax.boxplot(v, positions=[k], widths=0.45, showfliers=False, medianprops=dict(color="k", lw=0.9),
               boxprops=dict(lw=0.6), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
    ax.scatter(k + rng.uniform(-0.13, 0.13, len(v)), v, s=5, color=c, zorder=3, lw=0)
ax.axhline(1, color="0.5", ls="--", lw=0.6); ax.text(2.55, 1.0, "circle", va="bottom", ha="right", fontsize=7, color="0.4")
ax.set_xticks(range(3)); ax.set_xticklabels(labs, fontsize=7); ax.set_xlim(-0.6, 2.6)
ax.set_ylabel("Major / minor axis ratio"); ax.spines[["top", "right"]].set_visible(False)
ax.text(1, ax.get_ylim()[1], "Cross-section viewed along the body axis", ha="center", va="bottom", fontsize=7)
fig.text(0.02, 0.95, "(a)", fontweight="bold", va="top"); fig.text(ax.get_position().x0 - 0.06, 0.95, "(b)", fontweight="bold", va="top")
for ext in ("png", "pdf", "svg"):
    fig.savefig(f"FigS2_cross_section_roundness.{ext}", dpi=600 if ext == "png" else None, facecolor="white")
for k in keys+["long"]: print(k, "median", round(float(np.median(R[k])), 3), "IQR", np.percentile(R[k], [25, 75]).round(3), "max", round(float(R[k].max()), 3))

