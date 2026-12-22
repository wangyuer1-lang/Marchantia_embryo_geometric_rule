"""Draw Table 4 (flat-plane method, n = 105) as violin plots from table4_data.xlsx.

One panel per metric, one violin per group, each with a box plot
(median and IQR, whiskers at 1.5 IQR) and the individual cells as jittered points.

    angle_a_deg  : angle between the observed plane and the minimum-area plane
                   through the whole mother-cell centroid (a)
    percentile_a : area percentile of the observed plane among all directions (a)
    angle_c_deg  : same as angle_a_deg, through the centroid of the observed
                   division-wall mesh (c)
    percentile_c : same as percentile_a, for (c)

The Excel file has the sheets "data" (one row per cell) and "groups"
(plotting order, label and colour of each group).

Usage:
    python plot_table4_violin.py                     # show the figure
    python plot_table4_violin.py -o table4.png       # save it instead
    python plot_table4_violin.py --groups At Mp      # only some groups
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent

plt.rcParams["font.family"] = "serif"
plt.rcParams["font.serif"] = ["Times New Roman", "DejaVu Serif"]

PANELS = [
    ("angle_a_deg", "Angle difference (°)", "a: centroid of mother cell"),
    ("percentile_a", "Area percentile (%)", "a: centroid of mother cell"),
    ("angle_c_deg", "Angle difference (°)", "c: centroid of division wall"),
    ("percentile_c", "Area percentile (%)", "c: centroid of division wall"),
]

JITTER_WIDTH = 0.08
SEED = 0


def violin_panel(ax, data, groups, metric, ylabel, title, rng):
    values = [data.loc[data["group"] == g, metric].to_numpy() for g in groups["group"]]
    positions = np.arange(1, len(values) + 1)

    violins = ax.violinplot(values, positions, widths=0.8, showextrema=False)
    for body in violins["bodies"]:
        body.set_facecolor("0.85")
        body.set_edgecolor("0.45")
        body.set_alpha(1)

    ax.boxplot(values, positions=positions, widths=0.15, showfliers=False, patch_artist=True,
               boxprops={"facecolor": "white", "edgecolor": "black"},
               medianprops={"color": "black", "linewidth": 2},
               whiskerprops={"color": "black"}, capprops={"visible": False})

    for x, v, color in zip(positions, values, groups["color"]):
        ax.scatter(x + rng.uniform(-JITTER_WIDTH, JITTER_WIDTH, len(v)), v, s=12, color=color, zorder=3)

    ax.set_xticks(positions, [f"{label}\n(n={len(v)})" for label, v in zip(groups["label"], values)])
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=11)
    ax.spines[["top", "right"]].set_visible(False)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data", type=Path, default=HERE / "table4_data.xlsx")
    parser.add_argument("--groups", nargs="+", help="Groups to plot, in this order (default: all)")
    parser.add_argument("-o", "--output", type=Path, help="Save the figure here instead of showing it")
    args = parser.parse_args()

    data = pd.read_excel(args.data, sheet_name="data")
    groups = pd.read_excel(args.data, sheet_name="groups")
    if args.groups:
        groups = groups.set_index("group").loc[args.groups].reset_index()

    rng = np.random.default_rng(SEED)
    fig, axes = plt.subplots(2, 2, figsize=(10, 8))
    for ax, (metric, ylabel, title) in zip(axes.flat, PANELS):
        violin_panel(ax, data, groups, metric, ylabel, title, rng)
    fig.tight_layout()

    if args.output:
        fig.savefig(args.output, dpi=200, bbox_inches="tight")
        print(f"Saved {args.output}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
