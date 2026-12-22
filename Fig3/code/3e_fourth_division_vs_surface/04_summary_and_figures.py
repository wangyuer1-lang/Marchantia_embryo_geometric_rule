"""Summary tables and figures for the division-plane / epidermis angle analysis.

Adds one supplementary column to the event table: where along the embryo's own
long axis each division wall sits. The axis is the first principal component of
the embryo surface, signed so that + points at the broader pole (larger end-cap
radius).

NOTE for Arabidopsis: this is NOT the apical-basal axis. The suspensor is not
part of these meshes, so nothing in the mesh identifies the basal pole, and the
Marchantia epibasal / hypobasal end-cap rule does not transfer. Read this column
as "position along the embryo's own longest axis, polarity undetermined".
The 16-cell embryo proper is also nearly isotropic, so PC1 is weakly defined;
`pc1_anisotropy` records how weakly.
"""
from pathlib import Path
import importlib.util
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = Path(__file__).resolve().parent
FIG = OUT / "figures"
FIG.mkdir(exist_ok=True)

spec = importlib.util.spec_from_file_location("meas", OUT / "02_measure_angles.py")
meas = importlib.util.module_from_spec(spec)
spec.loader.exec_module(meas)

# Okabe-Ito colours, deliberately NOT the #E69F00 / #0072B2 pair the manuscript
# already reserves for epibasal / hypobasal.
C_PERI, C_OBL, C_ANTI = "#56B4E9", "#999999", "#D55E00"
CLS_COLOR = {"periclinal": C_PERI, "oblique": C_OBL, "anticlinal": C_ANTI}

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"],
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "savefig.dpi": 400, "figure.dpi": 400,
})


# ----------------------------------------------------------------------
#  Body axis and axial position of every wall
# ----------------------------------------------------------------------
def body_axis(emb):
    """PC1 of the embryo surface, signed so + points at the broader pole."""
    p = emb.points[np.unique(emb.tri[emb.lab != 0])]
    o = p.mean(0)
    _, vecs = np.linalg.eigh((p - o).T @ (p - o))
    axis = vecs[:, -1]
    t = (p - o) @ axis
    lo, hi = np.quantile(t, 0.02), np.quantile(t, 0.98)
    span = hi - lo
    perp = p - o - np.outer(t, axis)
    rad = np.linalg.norm(perp, axis=1)
    r_hi = rad[t > hi - 0.15 * span].mean()
    r_lo = rad[t < lo + 0.15 * span].mean()
    if r_hi < r_lo:                      # keep the broader pole at +
        axis, t, lo, hi = -axis, -t, -hi, -lo
        r_hi, r_lo = r_lo, r_hi
    lam = np.linalg.eigvalsh((p - o).T @ (p - o))
    return dict(origin=o, axis=axis, lo=float(lo), hi=float(hi),
                r_hypobasal=float(r_hi), r_epibasal=float(r_lo),
                anisotropy=float(np.sqrt(lam[-1] / lam[-2])))


rows = []
for f in sorted((OUT / "lineage").glob("At_*.json")):
    rec = json.loads(f.read_text())
    emb = meas.Embryo(rec["mesh"], exclude=rec["excluded_labels"])
    ax = body_axis(emb)
    for p in rec["terminal_sister_pairs"]:
        node = int(p["mother_node"])
        ga, gb = meas.node_children_cells(rec, node)
        w = emb.wall_from_points(ga, gb)
        if w is None:
            continue
        t = float((w["centre"] - ax["origin"]) @ ax["axis"])
        rows.append(dict(specimen=rec["specimen"], node=node,
                         axial_position=round(
                             2 * (t - ax["lo"]) / (ax["hi"] - ax["lo"]) - 1, 4),
                         endcap_radius_broad_pole=round(ax["r_hypobasal"], 3),
                         endcap_radius_narrow_pole=round(ax["r_epibasal"], 3),
                         pc1_anisotropy=round(ax["anisotropy"], 3)))
axial = pd.DataFrame(rows)

df = pd.read_csv(OUT / "division_plane_vs_epidermis_all_divisions.csv")
last = df[df.is_last_division].merge(axial, on=["specimen", "node"], how="left")
last["buries_a_daughter"] = last.exterior_frac_min < 0.05
last["short"] = last.specimen.str.replace("At_Embryo_16cell_", "", regex=False)
last.to_csv(OUT / "division_plane_vs_epidermis_last_division.csv", index=False)

# ----------------------------------------------------------------------
#  Tables
# ----------------------------------------------------------------------
per = (last.groupby("short")
       .agg(n_divisions=("angle_deg", "size"),
            n_periclinal=("orientation", lambda s: (s == "periclinal").sum()),
            n_oblique=("orientation", lambda s: (s == "oblique").sum()),
            n_anticlinal=("orientation", lambda s: (s == "anticlinal").sum()),
            n_buries_daughter=("buries_a_daughter", "sum"),
            median_angle=("angle_deg", "median"),
            min_angle=("angle_deg", "min"), max_angle=("angle_deg", "max"))
       .round(1).reset_index())
per.to_csv(OUT / "per_embryo_summary.csv", index=False)

lines = []


def say(s=""):
    print(s)
    lines.append(s)


say("Division plane vs outer (epidermal) surface - Arabidopsis 16-cell embryos")
say("=" * 74)
say(f"embryos            : {last.specimen.nunique()}")
say(f"division events    : {len(last)}  (last division of each cell, 8->16)")
say(f"angle convention   : 0 deg = plane parallel to epidermis (PERICLINAL)")
say(f"                     90 deg = plane perpendicular to it   (ANTICLINAL)")
say("")
say(f"median angle       : {last.angle_deg.median():.1f} deg   "
    f"(IQR {last.angle_deg.quantile(.25):.1f}-{last.angle_deg.quantile(.75):.1f}, "
    f"range {last.angle_deg.min():.1f}-{last.angle_deg.max():.1f})")
say("")
say("three-way call (<30 / 30-60 / >60 deg)")
for k in ["periclinal", "oblique", "anticlinal"]:
    n = (last.orientation == k).sum()
    say(f"  {k:<12} {n:>3}  ({n / len(last):5.1%})   "
        f"median {last.angle_deg[last.orientation == k].median():5.1f} deg")
say("")
say("independent check - divisions that bury a daughter (exterior fraction < 0.05)")
b = last.buries_a_daughter
say(f"  buried     {b.sum():>3}  angles {last.angle_deg[b].min():.1f}-"
    f"{last.angle_deg[b].max():.1f} deg")
say(f"  not buried {(~b).sum():>3}  angles {last.angle_deg[~b].min():.1f}-"
    f"{last.angle_deg[~b].max():.1f} deg")
if last.angle_deg[b].max() < last.angle_deg[~b].min():
    say(f"  the two groups do not overlap; the empty band is "
        f"{last.angle_deg[b].max():.1f}-{last.angle_deg[~b].min():.1f} deg")
else:
    say("  the two groups OVERLAP in angle, so burial does not track the angle"
        " here")
say("")
say("per embryo")
say(per.to_string(index=False))
say("")
say("supplementary - position of the wall along PC1 of the embryo "
    "(-1 narrow pole ... +1 broad pole; polarity NOT apical-basal)")
say(f"  PC1 anisotropy (sqrt of the eigenvalue ratio, 1.0 = isotropic): "
    f"median {axial.pc1_anisotropy.median():.2f}")
for k in ["periclinal", "oblique", "anticlinal"]:
    s = last.axial_position[last.orientation == k]
    say(f"  {k:<12} median {s.median():+.2f}   "
        f"IQR {s.quantile(.25):+.2f} to {s.quantile(.75):+.2f}")
from scipy.stats import mannwhitneyu
u, p = mannwhitneyu(last.axial_position[b], last.axial_position[~b])
say(f"  buried vs not buried: Mann-Whitney U={u:.0f}, p={p:.3g}")
(OUT / "summary.txt").write_text("\n".join(lines), encoding="utf-8")

# ----------------------------------------------------------------------
#  Figures
# ----------------------------------------------------------------------
handles = [Line2D([], [], marker="o", ls="", ms=4, mfc=CLS_COLOR[k],
                  mec="none", label=k) for k in CLS_COLOR]

# Fig 1 - distribution of angles
fig, ax = plt.subplots(figsize=(3.4, 2.1))
bins = np.arange(0, 95, 5)
for k in ["periclinal", "oblique", "anticlinal"]:
    ax.hist(last.angle_deg[last.orientation == k], bins=bins,
            color=CLS_COLOR[k], edgecolor="white", linewidth=0.4,
            stacked=True, bottom=None, label=k, alpha=1.0)
h, _ = np.histogram(last.angle_deg, bins=bins)
ax.set_xlim(0, 90)
ax.set_xticks(np.arange(0, 91, 15))
ax.set_xlabel("angle between division plane and epidermal surface (deg)")
ax.set_ylabel("divisions")
ax.legend(frameon=False, loc="upper left")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(FIG / "fig1_angle_distribution.png")
fig.savefig(FIG / "fig1_angle_distribution.svg")
plt.close(fig)

# Fig 2 - per embryo strip plot
fig, ax = plt.subplots(figsize=(5.0, 2.4))
order = list(per.short)
rng = np.random.default_rng(0)
for i, s in enumerate(order):
    g = last[last.short == s]
    x = i + rng.uniform(-0.16, 0.16, len(g))
    ax.scatter(x, g.angle_deg, s=16,
               c=[CLS_COLOR[o] for o in g.orientation],
               edgecolors="black", linewidths=0.3, zorder=3)
    ax.plot([i - 0.3, i + 0.3], [g.angle_deg.median()] * 2,
            color="black", lw=1.0, zorder=4)
ax.axhline(30, color="0.7", lw=0.5, ls=":")
ax.axhline(60, color="0.7", lw=0.5, ls=":")
ax.set_xticks(range(len(order)))
ax.set_xticklabels(order, rotation=40, ha="right")
ax.set_ylim(0, 92)
ax.set_yticks(np.arange(0, 91, 15))
ax.set_ylabel("angle to epidermal surface (deg)")
ax.legend(handles=handles, frameon=False, ncol=3, loc="lower center",
          bbox_to_anchor=(0.5, 1.0))
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(FIG / "fig2_per_embryo_angles.png")
fig.savefig(FIG / "fig2_per_embryo_angles.svg")
plt.close(fig)

# Fig 3 - angle vs the independent buried-daughter measure
fig, ax = plt.subplots(figsize=(3.2, 2.4))
ax.scatter(last.angle_deg, last.exterior_frac_min, s=16,
           c=[CLS_COLOR[o] for o in last.orientation],
           edgecolors="black", linewidths=0.3, zorder=3)
ax.axhline(0.05, color="0.6", lw=0.5, ls="--")
ax.axvspan(last.angle_deg[b].max(), last.angle_deg[~b].min(),
           color="0.9", zorder=0)
ax.set_xlabel("angle to epidermal surface (deg)")
ax.set_ylabel("exterior surface fraction\nof the more buried daughter")
ax.set_xlim(0, 92)
ax.set_xticks(np.arange(0, 91, 15))
ax.legend(handles=handles, frameon=False, loc="lower right")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(FIG / "fig3_angle_vs_buried_daughter.png")
fig.savefig(FIG / "fig3_angle_vs_buried_daughter.svg")
plt.close(fig)

# Fig 4 - composition per embryo
fig, ax = plt.subplots(figsize=(4.4, 2.2))
bottom = np.zeros(len(per))
for k in ["periclinal", "oblique", "anticlinal"]:
    v = per[f"n_{k}"].values
    ax.bar(per.short, v, bottom=bottom, color=CLS_COLOR[k], label=k,
           edgecolor="white", linewidth=0.5)
    bottom += v
ax.set_ylabel("divisions")
ax.set_xticks(range(len(per)))
ax.set_xticklabels(per.short, rotation=40, ha="right")
ax.legend(frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.0))
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(FIG / "fig4_composition_per_embryo.png")
fig.savefig(FIG / "fig4_composition_per_embryo.svg")
plt.close(fig)

# Fig 5 (supplementary) - angle vs position along the body axis
fig, ax = plt.subplots(figsize=(3.2, 2.4))
ax.scatter(last.axial_position, last.angle_deg, s=16,
           c=[CLS_COLOR[o] for o in last.orientation],
           edgecolors="black", linewidths=0.3, zorder=3)
ax.axvline(0, color="0.85", lw=0.5)
ax.set_xlabel("position along embryo PC1\n(polarity not apical-basal)")
ax.set_ylabel("angle to epidermal surface (deg)")
ax.set_ylim(0, 92)
ax.set_yticks(np.arange(0, 91, 15))
ax.set_xlim(-1.05, 1.05)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(FIG / "fig5_supp_angle_vs_body_axis.png")
fig.savefig(FIG / "fig5_supp_angle_vs_body_axis.svg")
plt.close(fig)

print("\nfigures written to", FIG)
