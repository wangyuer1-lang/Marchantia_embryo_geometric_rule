"""Before/after for Fig. 4b,c: current values (division_plane_vs_minimal.xlsx) vs recomputed with wall_metrics.py."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu

D = Path(__file__).resolve().parent
old = pd.read_csv(r"<local>/division_plane_data_long.csv")
new = pd.read_csv(D / "fig4_wall_metrics_recomputed.csv")
mpl.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman"], "font.size": 8,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
COL = {"2-cell": "#595959", "4-cell epibasal": "#E69F00", "4-cell hypobasal": "#0072B2"}


def nrd0(x):
    s = min(np.std(x, ddof=1), np.subtract(*np.percentile(x, [75, 25])) / 1.34); return 0.9 * s * len(x) ** -0.2


def kde(x, g):
    h = nrd0(x); k = lambda t: np.exp(-0.5 * ((t[:, None] - x[None, :]) / h) ** 2).sum(1) / (len(x) * h * np.sqrt(2 * np.pi))
    return k(g) + k(-g)


fig, axs = plt.subplots(2, 3, figsize=(16.9 / 2.54, 9 / 2.54), constrained_layout=True)
rows = []
for i, (col, lab) in enumerate([("mean_curvature", "Mean curvature of division wall"), ("distance", "Centroid-to-division-plane distance")]):
    xmax = max(old[col].max(), new[col].max())
    g = np.linspace(0, xmax, 400)
    for j, grp in enumerate(COL):
        a = old.loc[old.stage == grp, col].to_numpy(); b = new.loc[new.group == grp, col].to_numpy()
        ax = axs[i, j]
        ax.fill_between(g, kde(a, g), color="#BBBBBB", alpha=0.6, lw=0, label="Current Fig. 4")
        ax.plot(g, kde(b, g), color=COL[grp], lw=1.3, label="Recomputed")
        ax.set_xlim(0, xmax); ax.set_ylim(0, None)
        ax.set_title(grp, fontsize=8, fontweight="bold"); ax.set_xlabel(lab, fontsize=7.5)
        if j == 0: ax.set_ylabel("Count")
        ax.text(0.97, 0.45, f"median\n{np.median(a):.3f} → {np.median(b):.3f}", transform=ax.transAxes, ha="right", fontsize=7)
        if i == 0 and j == 0: ax.legend(loc="upper right", fontsize=7)
        rows.append(dict(metric=col, group=grp, n_old=len(a), n_new=len(b), median_old=np.median(a), median_new=np.median(b),
                         q1_old=np.percentile(a, 25), q3_old=np.percentile(a, 75), q1_new=np.percentile(b, 25), q3_new=np.percentile(b, 75),
                         MWU_P_old_vs_new=mannwhitneyu(a, b).pvalue))
fig.savefig(D / "Fig4bc_before_after.png", dpi=250)
t = pd.DataFrame(rows); t.to_csv(D / "Fig4bc_before_after_summary.csv", index=False)
print(t.round(4).to_string(index=False))
# does the between-group pattern hold?
for col in ["mean_curvature", "distance"]:
    from scipy.stats import kruskal
    po = kruskal(*[old.loc[old.stage == g, col] for g in COL]).pvalue
    pn = kruskal(*[new.loc[new.group == g, col] for g in COL]).pvalue
    print(col, "Kruskal-Wallis across 3 groups: current P =", round(po, 4), " recomputed P =", round(pn, 4))
