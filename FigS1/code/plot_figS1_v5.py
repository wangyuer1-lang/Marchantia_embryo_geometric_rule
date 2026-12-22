import csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import mannwhitneyu
plt.rcParams.update({"font.family": ["Times New Roman", "serif"], "font.size": 8, "svg.fonttype": "none", "pdf.fonttype": 42,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
rows = list(csv.DictReader(open("live_vs_fixed_midsection.csv"))); O = np.load("live_vs_fixed_outlines.npy", allow_pickle=True).item()
size = list(csv.DictReader(open("size_live_fixed.csv")))
G = ["Live", "Fixed"]; C = {"Live": "#4d9221", "Fixed": "0.45"}
STG = {r["embryo"]: r["stage"] for r in rows}
A = [("2-cell", "Live", "2cell"), ("4-cell", "Live", "4cell"), ("8-cell", "Live", "8cell"), ("Fixed", "Fixed", None)]
fig = plt.figure(figsize=(169/25.4, 62/25.4))
gs = fig.add_gridspec(1, 4, width_ratios=[2.0, 0.85, 0.85, 0.85], wspace=0.55, left=0.01, right=0.99, bottom=0.2, top=0.84)
sub = gs[0].subgridspec(2, 2, wspace=0.0, hspace=0.18); th = np.linspace(0, 2*np.pi, 300)
for j, (lab, g, stg) in enumerate(A):
    ax = fig.add_subplot(sub[j // 2, j % 2]); ax.set_aspect("equal"); ax.axis("off"); n = 0
    for k, poly in O.items():
        if not k.startswith(g + "|") or (stg and STG.get(k.split("|", 1)[1]) != stg): continue
        h = poly - poly.mean(0); w, V = np.linalg.eigh(np.cov(h.T)); h = h @ V[:, ::-1]
        hh = np.vstack([h, h[:1]]); area = 0.5*abs(np.dot(hh[:-1, 0], hh[1:, 1]) - np.dot(hh[1:, 0], hh[:-1, 1]))
        hh = hh / np.sqrt(area/np.pi); ax.plot(hh[:, 0], hh[:, 1], color=C[g], lw=0.4, alpha=0.6); n += 1
    ax.plot(np.cos(th), np.sin(th), color="#b2182b", lw=0.8, ls="--")
    ax.set_xlim(-1.4, 1.4); ax.set_ylim(-1.2, 1.25); ax.text(0, 1.2, lab, ha="center", va="bottom"); print(lab, n)
fig.legend(handles=[Line2D([], [], color="#b2182b", lw=0.8, ls="--", label="Circle of equal area")], loc="lower center", bbox_to_anchor=(0.2, 0.02), frameon=False, fontsize=7)
def box(ax, data, ylab, scale=1.0):
    rng = np.random.default_rng(3); vals = []
    for k, g in enumerate(G):
        v = np.array([float(r[data]) for r in (rows if data == "ratio" else size) if r["group"] == g]) * scale; vals.append(v)
        ax.boxplot(v, positions=[k], widths=0.5, showfliers=False, medianprops=dict(color="k", lw=0.9), boxprops=dict(lw=0.6), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
        ax.scatter(k + rng.uniform(-0.14, 0.14, len(v)), v, s=4, color=C[g], lw=0, zorder=3)
    p = mannwhitneyu(*vals).pvalue; st = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"
    top = max(v.max() for v in vals); lo = min(v.min() for v in vals); y = top + 0.06*(top - lo)
    ax.plot([0, 0, 1, 1], [y - 0.02*(top-lo), y, y, y - 0.02*(top-lo)], color="k", lw=0.6); ax.text(0.5, y, st, ha="center", va="bottom")
    ax.set_ylim(lo - 0.05*(top-lo), top + 0.18*(top-lo))
    ax.set_xticks([0, 1]); ax.set_xticklabels(G); ax.set_xlim(-0.6, 1.6); ax.set_ylabel(ylab); ax.spines[["top", "right"]].set_visible(False)
    return p
axb = fig.add_subplot(gs[1]); pb = box(axb, "ratio", "Cross-section major / minor axis"); axb.axhline(1, color="0.5", ls="--", lw=0.6)
axc = fig.add_subplot(gs[2]); pc = box(axc, "length_um", "Long-axis length (µm)")
axd = fig.add_subplot(gs[3]); pd = box(axd, "volume_um3", "Volume (10$^3$ µm$^3$)", 1e-3)
for lab, x in zip("abcd", [0.01, axb.get_position().x0 - 0.06, axc.get_position().x0 - 0.06, axd.get_position().x0 - 0.06]):
    fig.text(x, 0.95, f"({lab})", fontweight="bold", va="top")
for ext in ("png", "pdf", "svg"): fig.savefig(f"FigS1_live_vs_fixed_v5.{ext}", dpi=600 if ext == "png" else None, facecolor="white")
print("p ratio", pb, "length", pc, "volume", pd)
