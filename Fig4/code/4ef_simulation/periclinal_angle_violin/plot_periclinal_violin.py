"""Draw the periclinal-division angle violin plot from periclinal_angle_data.xlsx.

Angle between the observed division plane and the minimum-area plane through
the mother-cell centroid, for 16-cell-stage cells undergoing periclinal
(inner/outer) divisions in Marchantia and Arabidopsis. Each violin shows the
kernel density (cut at the data range), a box plot (median, IQR, whiskers at
1.5 IQR) and every cell as a jittered point.

The Excel file has the sheets "data" (species, cell_id, angle_deg) and
"species" (plotting order and point colour).

Usage:
    python plot_periclinal_violin.py                    # show the figure
    python plot_periclinal_violin.py -o periclinal.png  # save it instead
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent

plt.rcParams["font.family"] = "serif"
plt.rcParams["font.serif"] = ["Times New Roman", "DejaVu Serif"]

JITTER_WIDTH = 0.08
SEED = 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data", type=Path, default=HERE / "periclinal_angle_data.xlsx")
    parser.add_argument("-o", "--output", type=Path, help="Save the figure here instead of showing it")
    args = parser.parse_args()

    data = pd.read_excel(args.data, sheet_name="data")
    species = pd.read_excel(args.data, sheet_name="species")

    values = [data.loc[data["species"] == s, "angle_deg"].to_numpy() for s in species["species"]]
    positions = np.arange(1, len(values) + 1)

    fig, ax = plt.subplots(figsize=(5, 3.6))

    violins = ax.violinplot(values, positions, widths=0.8, showextrema=False)
    for body in violins["bodies"]:
        body.set_facecolor("0.85")
        body.set_edgecolor("0.45")
        body.set_alpha(1)

    ax.boxplot(values, positions=positions, widths=0.15, showfliers=False, patch_artist=True,
               boxprops={"facecolor": "white", "edgecolor": "black"},
               medianprops={"color": "black", "linewidth": 2},
               whiskerprops={"color": "black"}, capprops={"visible": False})

    rng = np.random.default_rng(SEED)
    for x, v, color in zip(positions, values, species["color"]):
        ax.scatter(x + rng.uniform(-JITTER_WIDTH, JITTER_WIDTH, len(v)), v, s=12, color=color, zorder=3)

    ax.set_xticks(positions, species["species"])
    ax.set_yticks([0, 25, 50, 75])
    ax.set_ylabel("Angle difference (°)")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()

    if args.output:
        fig.savefig(args.output, dpi=200, bbox_inches="tight")
        print(f"Saved {args.output}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
