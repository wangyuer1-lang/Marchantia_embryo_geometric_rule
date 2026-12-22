"""Build table4_data.xlsx from the flat-plane summary CSV (105 cells).

You only need this script to regenerate the data file. To draw the figure,
run plot_table4_violin.py, which reads table4_data.xlsx alone.

The output has three sheets:
    data    : one row per mother cell (cell_id, group, the four plotted metrics)
    groups  : plotting order, axis label and point colour of each group
    summary : median and IQR per group and metric (the values in Table 4)

Usage:
    python make_table4_data.py --csv PATH/flat_plane_summary_105.csv [--output PATH]
"""

import argparse
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent

METRICS = ["angle_a_deg", "percentile_a", "angle_c_deg", "percentile_c"]

GROUPS = pd.DataFrame(
    [
        ("At", "Arabidopsis", "#1F77B4"),
        ("Mp", "Marchantia", "#D55E00"),
        ("type1", "type1", "#009E73"),
        ("type2", "type2", "#CC79A7"),
    ],
    columns=["group", "label", "color"],
)


def summarize(data):
    """Median and interquartile range of each metric per group."""
    rows = []
    for group in GROUPS["group"]:
        values = data.loc[data["group"] == group, METRICS]
        for metric in METRICS:
            q1, median, q3 = values[metric].quantile([0.25, 0.5, 0.75])
            rows.append({"group": group, "n": len(values), "metric": metric,
                         "median": median, "q1": q1, "q3": q3})
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--csv", type=Path, required=True, help="flat_plane_summary_105.csv")
    parser.add_argument("--output", type=Path, default=HERE / "table4_data.xlsx")
    args = parser.parse_args()

    data = pd.read_csv(args.csv).rename(columns={"name": "cell_id"})[["cell_id", "group", *METRICS]]
    summary = summarize(data)

    with pd.ExcelWriter(args.output) as writer:
        data.to_excel(writer, sheet_name="data", index=False)
        GROUPS.to_excel(writer, sheet_name="groups", index=False)
        summary.to_excel(writer, sheet_name="summary", index=False)

    print(summary.round(1).to_string(index=False))
    print(f"Saved {args.output}")


if __name__ == "__main__":
    main()
