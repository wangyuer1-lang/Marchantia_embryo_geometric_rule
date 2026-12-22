"""Check the rerun scan against Osada's simulation values, then show Δθ / Δφ (Fig. 4d style) for the 16-cell groups.
Draft for review only; Fig. 5 is not changed."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

D = Path(__file__).resolve().parent
SRC = Path(r"<local>/Fig5_inner_outer_reanalysis_20261007")
sc = pd.read_csv(D / "fig5_scan_16cell.csv")
sim = pd.read_csv(SRC / "simulation_events.csv")
mpl.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman"], "font.size": 8,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
MP, AT = "#D9700E", "#009E73"
GROUPS = [("MP_no", "Marchantia,\nno inner cell", MP, "o"), ("MP_inner", "Marchantia,\ninner cell formed", MP, "^"),
          ("AT_upper", "Arabidopsis\napical", AT, "^"), ("AT_lower", "Arabidopsis\nbasal", AT, "^")]

# ---- 1. agreement with Osada's flat-plane simulation (matched events)
m = sim.merge(sc, on="event_id", how="inner")
print("matched events:", len(m), "of", len(sim))
for a, b in [("percentile_a", "centroid_percentile"), ("angle_a_deg", "centroid_angle_deg"),
             ("percentile_c", "wallcentre_percentile"), ("angle_c_deg", "wallcentre_angle_deg")]:
    rho = spearmanr(m[a], m[b]).correlation
    print(f"  {a:14s} vs rerun: Spearman {rho:.3f}, median |diff| {np.median(np.abs(m[a] - m[b])):.2f}")
print(m.groupby("plot_group")[["percentile_a", "centroid_percentile", "percentile_c", "wallcentre_percentile"]].median().round(2))

# ---- 2. summary of the decomposition
summ = sc.groupby("group")[["centroid_theta_obs", "centroid_theta_min", "centroid_dtheta", "centroid_dphi",
                             "wallcentre_dtheta", "wallcentre_dphi", "centroid_angle_deg"]].median().round(1)
print(summ)
summ.to_csv(D / "fig5_scan_summary.csv")

# ---- 3. Fig. 4d-style plot: Δθ and Δφ, paired per division, centroid setting
fig, ax = plt.subplots(figsize=(16.9 / 2.54, 5.2 / 2.54), constrained_layout=True)
rng = np.random.default_rng(0)
for gi, (g, lab, c, mk) in enumerate(GROUPS):
    s = sc[sc.group == g]
    pos = [gi * 3.0, gi * 3.0 + 1.0]; vals = [s.centroid_dtheta.to_numpy(), s.centroid_dphi.to_numpy()]
    jit = rng.uniform(-0.08, 0.08, (2, len(s)))
    for k in range(len(s)):
        ax.plot([pos[0] + jit[0, k], pos[1] + jit[1, k]], [vals[0][k], vals[1][k]], color="#C8C8C8", lw=0.5, zorder=1)
    for p, v, j in zip(pos, vals, jit):
        v = v[~np.isnan(v)]
        parts = ax.violinplot(v, [p], widths=0.75, showextrema=False)
        for b in parts["bodies"]:
            b.set_facecolor("#D9D9D9"); b.set_edgecolor("#737373"); b.set_alpha(1)
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        ax.add_patch(plt.Rectangle((p - 0.09, q1), 0.18, q3 - q1, facecolor="white", edgecolor="k", lw=0.9, zorder=3))
        ax.plot([p - 0.09, p + 0.09], [med, med], color="k", lw=1.4, zorder=4)
        ax.scatter(p + j[:len(v)], v, s=8, color=c, marker=mk, lw=0, zorder=5)
    ax.text(gi * 3.0 + 0.5, -24, lab, ha="center", va="top")
ax.set_xticks([x for gi in range(4) for x in (gi * 3.0, gi * 3.0 + 1.0)], ["Δθ", "Δφ"] * 4)
ax.set_ylim(0, 92); ax.set_yticks([0, 30, 60, 90]); ax.set_ylabel("Angle difference (°)")
ax.set_title("Angular difference from the minimum-area plane (reference axis: inward radial axis)", fontsize=8, fontweight="bold")
fig.savefig(D / "fig5_dtheta_dphi_draft.png", dpi=300)
print("saved")
