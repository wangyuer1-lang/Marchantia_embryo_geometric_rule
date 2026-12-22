"""Draw Figure 4d from fig4d_data.xlsx.

Cumulative distribution of the equal-angle percentile of the observed division
plane: among candidate planes at about the same angle from the minimum-area
plane, the fraction whose area excess is <= that of the observed plane.
A uniform distribution (dashed diagonal) means the observed plane is no better
than a random plane at that angle; curves above the diagonal mean the observed
plane is biased towards smaller areas. D and p are from a one-sample
Kolmogorov-Smirnov test against Uniform(0, 1).

The Excel file has two sheets:
    data   : one row per mother cell (series, cell_id, percentile, ...)
    series : one row per curve (series, label, color, n)

Usage:
    python plot_fig4d.py                          # show the figure
    python plot_fig4d.py -o fig4d.png             # save it instead
    python plot_fig4d.py --data other_data.xlsx -o fig4d.pdf
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import kstest

HERE = Path(__file__).resolve().parent


def ecdf(values):
    """Sorted values and their cumulative fraction, padded with (0, 0) and (1, 1)."""
    x = np.sort(values)
    y = np.arange(1, len(x) + 1) / len(x)
    return np.concatenate(([0.0], x, [1.0])), np.concatenate(([0.0], y, [1.0]))


def plot_series(ax, percentiles, label, color):
    D, p_value = kstest(percentiles, "uniform")
    x, y = ecdf(percentiles)
    ax.plot(x, y, color=color, linewidth=1.8, label=f"{label} (D={D:.3f}, p={p_value:.3f})")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data", type=Path, default=HERE / "fig4d_data.xlsx")
    parser.add_argument("-o", "--output", type=Path, help="Save the figure here instead of showing it")
    args = parser.parse_args()

    data = pd.read_excel(args.data, sheet_name="data")
    series = pd.read_excel(args.data, sheet_name="series")

    fig, ax = plt.subplots(figsize=(6.5, 5.2))
    for _, s in series.iterrows():
        percentiles = data.loc[data["series"] == s["series"], "percentile"].to_numpy()
        plot_series(ax, percentiles, s["label"], s["color"])
    ax.plot([0, 1], [0, 1], color="0.7", linestyle="--", linewidth=1, label="Uniform reference")

    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel("Percentile within equal-angle planes")
    ax.set_ylabel("Cumulative density")
    ax.set_title("Percentile within equal-angle planes", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="best", fontsize=9)
    fig.tight_layout()

    if args.output:
        fig.savefig(args.output, dpi=200)
        print(f"Saved {args.output}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
