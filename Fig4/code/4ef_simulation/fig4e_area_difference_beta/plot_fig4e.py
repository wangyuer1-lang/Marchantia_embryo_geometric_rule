"""Draw Figure 4e from fig4e_data.xlsx.

Cumulative distribution of the area difference delta between the plane closest
to the observed division plane and the minimum-area plane, for the 2-cell and
4-cell stages (points: data; curves: fitted model with inverse temperature beta).

The Excel file has two sheets:
    data : one row per mother cell (stage, cell_id, ..., delta)
    fit  : one row per stage (stage, n, beta, label and colours)

Usage:
    python plot_fig4e.py                          # show the figure
    python plot_fig4e.py -o fig4e.png             # save it instead
    python plot_fig4e.py --data other_data.xlsx -o fig4e.pdf
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent

plt.rcParams["font.family"] = "serif"
plt.rcParams["font.serif"] = ["Times New Roman", "DejaVu Serif"]


def logistic_cdf(x, beta):
    """Cumulative distribution of p(x) ~ 1 / (1 + exp(beta * x)), normalised on [0, 1]."""
    def antiderivative(t):
        return t - np.log1p(np.exp(beta * t)) / beta

    return (antiderivative(x) - antiderivative(0.0)) / (antiderivative(1.0) - antiderivative(0.0))


def plot_stage(ax, deltas, fit):
    """Empirical CDF (path + points) and the fitted model curve for one stage."""
    x = np.sort(deltas)
    ecdf = np.arange(1, len(x) + 1) / len(x)
    ax.plot(x, ecdf, color=fit["path_color"])
    ax.scatter(x, ecdf, s=10, color=fit["point_color"], alpha=0.5)

    x_model = np.linspace(0, 1, 1000)
    ax.plot(x_model, logistic_cdf(x_model, fit["beta"]), color=fit["fit_color"],
            label=f"{fit['label']}\nbeta={fit['beta']}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data", type=Path, default=HERE / "fig4e_data.xlsx")
    parser.add_argument("-o", "--output", type=Path, help="Save the figure here instead of showing it")
    args = parser.parse_args()

    data = pd.read_excel(args.data, sheet_name="data")
    fits = pd.read_excel(args.data, sheet_name="fit")

    fig, ax = plt.subplots()
    for _, fit in fits.iterrows():
        plot_stage(ax, data.loc[data["stage"] == fit["stage"], "delta"].to_numpy(), fit)
    ax.legend(loc="lower right")

    if args.output:
        fig.savefig(args.output, dpi=200, bbox_inches="tight")
        print(f"Saved {args.output}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
