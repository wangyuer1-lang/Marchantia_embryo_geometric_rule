"""Arabidopsis vs Marchantia: the 8-to-16 division plane against the epidermis.

Both series were measured with the identical pipeline (same lineage engine, same
real-wall normal, same epidermal-patch rule), so the two sets of angles are
directly comparable. Reads the Marchantia result from its sibling folder.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu

OUT = Path(__file__).resolve().parent
MP = OUT.parent / "division_plane_vs_epidermis_16cell"
FIG = OUT / "figures"
FIG.mkdir(exist_ok=True)

C_PERI, C_OBL, C_ANTI = "#56B4E9", "#999999", "#D55E00"
CLS = {"periclinal": C_PERI, "oblique": C_OBL, "anticlinal": C_ANTI}
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"],
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "savefig.dpi": 400, "figure.dpi": 400,
})

at = pd.read_csv(OUT / "division_plane_vs_epidermis_last_division.csv")
mp = pd.read_csv(MP / "division_plane_vs_epidermis_last_division.csv")
at["species"] = "Arabidopsis"
mp["species"] = "Marchantia"
both = pd.concat([at, mp], ignore_index=True)
both.to_csv(OUT / "species_comparison_events.csv", index=False)

lines = []


def say(s=""):
    print(s)
    lines.append(s)


say("8-to-16 division plane vs epidermal surface: Arabidopsis vs Marchantia")
say("=" * 74)
say("0 deg = plane parallel to the epidermis (periclinal, makes an inner cell)")
say("90 deg = plane perpendicular to it (anticlinal, both daughters stay outer)")
say("")
for name, d in [("Arabidopsis", at), ("Marchantia", mp)]:
    say(f"{name:<12} embryos={d.specimen.nunique():>3}  events={len(d):>3}  "
        f"median={d.angle_deg.median():5.1f} deg  "
        f"IQR {d.angle_deg.quantile(.25):.1f}-{d.angle_deg.quantile(.75):.1f}  "
        f"range {d.angle_deg.min():.1f}-{d.angle_deg.max():.1f}")
    n = len(d)
    for k in ["periclinal", "oblique", "anticlinal"]:
        c = (d.orientation == k).sum()
        say(f"    {k:<12} {c:>3}  ({c / n:5.1%})")
say("")
u, p = mannwhitneyu(at.angle_deg, mp.angle_deg)
say(f"Mann-Whitney on the angle: U={u:.0f}, p={p:.3g}")
say(f"periclinal fraction: Arabidopsis "
    f"{(at.orientation == 'periclinal').mean():.1%} of {len(at)}, "
    f"Marchantia {(mp.orientation == 'periclinal').mean():.1%} of {len(mp)}")
say("")
say("per embryo, number of periclinal divisions out of the round")
for name, d in [("Arabidopsis", at), ("Marchantia", mp)]:
    per = d.groupby("short").apply(
        lambda g: (g.orientation == "periclinal").sum(), include_groups=False)
    say(f"  {name:<12} " + ", ".join(f"{k}={v}" for k, v in per.items()))
    say(f"  {'':<12} mean {per.mean():.2f} of 8, range {per.min()}-{per.max()}")
say("")
say("consistency between embryos (spread of the per-embryo median angle)")
for name, d in [("Arabidopsis", at), ("Marchantia", mp)]:
    med = d.groupby("short").angle_deg.median()
    say(f"  {name:<12} per-embryo medians {med.min():.1f}-{med.max():.1f} deg  "
        f"(spread {med.max() - med.min():.1f})")
(OUT / "species_comparison.txt").write_text("\n".join(lines), encoding="utf-8")

# ----------------------------------------------------------------------
fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.3),
                         gridspec_kw={"width_ratios": [1.15, 1.0, 1.0]})

# A - the two angle distributions
ax = axes[0]
bins = np.arange(0, 95, 5)
for k in ["periclinal", "oblique", "anticlinal"]:
    ax.hist(mp.angle_deg[mp.orientation == k], bins=bins, color=CLS[k],
            edgecolor="white", linewidth=0.3)
    ax.hist(-at.angle_deg[at.orientation == k], bins=-bins[::-1], color=CLS[k],
            edgecolor="white", linewidth=0.3)
ax.axvline(0, color="black", lw=0.7)
ax.set_xlim(-90, 90)
ax.set_xticks([-90, -45, 0, 45, 90])
ax.set_xticklabels(["90", "45", "0", "45", "90"])
ax.set_xlabel("angle to epidermal surface (deg)")
ax.set_ylabel("divisions")
ax.text(-88, ax.get_ylim()[1] * 0.92, "Arabidopsis", ha="left", style="italic")
ax.text(88, ax.get_ylim()[1] * 0.92, "Marchantia", ha="right", style="italic")
ax.spines[["top", "right"]].set_visible(False)

# B - every event, one column per species
ax = axes[1]
rng = np.random.default_rng(1)
for i, (name, d) in enumerate([("Arabidopsis", at), ("Marchantia", mp)]):
    x = i + rng.uniform(-0.22, 0.22, len(d))
    ax.scatter(x, d.angle_deg, s=9, c=[CLS[o] for o in d.orientation],
               edgecolors="black", linewidths=0.2, zorder=3)
    ax.plot([i - 0.34, i + 0.34], [d.angle_deg.median()] * 2, color="black",
            lw=1.2, zorder=4)
ax.axhline(30, color="0.75", lw=0.5, ls=":")
ax.axhline(60, color="0.75", lw=0.5, ls=":")
ax.set_xticks([0, 1])
ax.set_xticklabels(["Arabidopsis\nn=%d" % len(at), "Marchantia\nn=%d" % len(mp)],
                   style="italic")
ax.set_ylim(0, 92)
ax.set_yticks(np.arange(0, 91, 15))
ax.set_ylabel("angle to epidermal surface (deg)")
ax.spines[["top", "right"]].set_visible(False)

# C - periclinal divisions per embryo
ax = axes[2]
for i, (name, d) in enumerate([("Arabidopsis", at), ("Marchantia", mp)]):
    per = d.groupby("short").apply(
        lambda g: (g.orientation == "periclinal").sum(), include_groups=False)
    x = i + rng.uniform(-0.2, 0.2, len(per))
    ax.scatter(x, per.values, s=18, color=C_PERI, edgecolors="black",
               linewidths=0.3, zorder=3)
    ax.plot([i - 0.34, i + 0.34], [np.median(per.values)] * 2, color="black",
            lw=1.2, zorder=4)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Arabidopsis\n8 embryos", "Marchantia\n10 embryos"],
                   style="italic")
ax.set_ylim(-0.4, 8.4)
ax.set_yticks(range(0, 9, 2))
ax.set_ylabel("periclinal divisions per embryo")
ax.spines[["top", "right"]].set_visible(False)

fig.tight_layout()
fig.savefig(FIG / "fig6_species_comparison.png")
fig.savefig(FIG / "fig6_species_comparison.svg")
plt.close(fig)
print("\nwrote", FIG / "fig6_species_comparison.png")
