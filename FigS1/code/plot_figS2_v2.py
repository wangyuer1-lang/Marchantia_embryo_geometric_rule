import csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import mannwhitneyu
plt.rcParams.update({"font.family": ["Times New Roman", "serif"], "font.size": 8, "svg.fonttype": "none", "pdf.fonttype": 42,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
rows = list(csv.DictReader(open("midsection_metrics.csv"))); O = np.load("midsection_outlines.npy", allow_pickle=True).item()
G = ["Live 4-cell", "Fixed 4-cell"]; LAB = {"Live 4-cell": "Live", "Fixed 4-cell": "Fixed"}; C = {"Live 4-cell": "#4d9221", "Fixed 4-cell": "0.45"}
fig = plt.figure(figsize=(169/25.4, 62/25.4))
gs = fig.add_gridspec(1, 2, width_ratios=[1.5, 1.0], wspace=0.22, left=0.02, right=0.98, bottom=0.2, top=0.84)
sub = gs[0].subgridspec(1, 2, wspace=0.05)
th = np.linspace(0, 2*np.pi, 300)
for j, g in enumerate(G):
    ax = fig.add_subplot(sub[j]); ax.set_aspect("equal"); ax.axis("off")
    n = 0
    for k, poly in O.items():
        if not k.startswith(g + "|"): continue
        h = poly - poly.mean(0); w, V = np.linalg.eigh(np.cov(h.T)); h = h @ V[:, ::-1]
        hh = np.vstack([h, h[:1]]); area = 0.5*abs(np.dot(hh[:-1, 0], hh[1:, 1]) - np.dot(hh[1:, 0], hh[:-1, 1]))
        hh = hh / np.sqrt(area/np.pi); ax.plot(hh[:, 0], hh[:, 1], color=C[g], lw=0.45, alpha=0.6); n += 1
    ax.plot(np.cos(th), np.sin(th), color="#b2182b", lw=0.9, ls="--")
    ax.set_xlim(-1.4, 1.4); ax.set_ylim(-1.45, 1.3)
    ax.text(0, 1.38, LAB[g], ha="center", va="bottom"); ax.text(0, -1.4, f"n = {n}", ha="center", va="top")
fig.legend(handles=[Line2D([], [], color="#b2182b", lw=0.9, ls="--", label="Circle of equal area")], loc="lower center",
           bbox_to_anchor=(0.3, 0.02), frameon=False, fontsize=7)
ax = fig.add_subplot(gs[1]); rng = np.random.default_rng(2)
for k, g in enumerate(G):
    v = np.array([float(r["ratio"]) for r in rows if r["group"] == g])
    ax.boxplot(v, positions=[k], widths=0.45, showfliers=False, medianprops=dict(color="k", lw=0.9), boxprops=dict(lw=0.6), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
    ax.scatter(k + rng.uniform(-0.13, 0.13, len(v)), v, s=5, color=C[g], lw=0, zorder=3)
L = [float(r["ratio"]) for r in rows if r["group"] == "Live 4-cell"]; F = [float(r["ratio"]) for r in rows if r["group"] == "Fixed 4-cell"]
p = mannwhitneyu(L, F).pvalue; star = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"
y = max(L + F) * 1.02; ax.plot([0, 0, 1, 1], [y - 0.005, y, y, y - 0.005], color="k", lw=0.6); ax.text(0.5, y, star, ha="center", va="bottom")
ax.axhline(1, color="0.5", ls="--", lw=0.6)
ax.set_xticks(range(2)); ax.set_xticklabels(["Live", "Fixed"]); ax.set_xlim(-0.6, 1.6)
ax.set_ylabel("Major / minor axis ratio"); ax.spines[["top", "right"]].set_visible(False)
fig.text(0.02, 0.95, "(a)", fontweight="bold", va="top"); fig.text(ax.get_position().x0 - 0.09, 0.95, "(b)", fontweight="bold", va="top")
for ext in ("png", "pdf", "svg"): fig.savefig(f"FigS2_cross_section_roundness.{ext}", dpi=600 if ext == "png" else None, facecolor="white")
print("p", p)
