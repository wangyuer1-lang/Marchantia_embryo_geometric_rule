"""Build periclinal_angle_data.xlsx from the 16-cell simulation workbooks.

You only need this script to regenerate the data file. To draw the figure,
run plot_periclinal_violin.py, which reads periclinal_angle_data.xlsx alone.

For each mother cell undergoing a periclinal (inner/outer) division, the
plotted value is the angle between the observed division plane and the
minimum-area plane among all candidate planes through the mother-cell centroid
(0° = same orientation, 90° = perpendicular).

Each workbook has one sheet per cell. Row 0 is the observed division plane;
rows 1.. are the candidate planes (theta, phi and the area "Area_centroid").

Usage:
    python make_periclinal_data.py \
        --marchantia Marchantia_multi_cell.xlsx \
        --arabidopsis Arabidopsis_16cell_1.xlsx Arabidopsis_16cell_2.xlsx \
        [--output periclinal_angle_data.xlsx]
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent

COL_THETA, COL_PHI, COL_AREA_CENTROID = 1, 2, 4

SPECIES = pd.DataFrame(
    [("Marchantia", "#D55E00"), ("Arabidopsis", "#1F77B4")],
    columns=["species", "color"],
)


def normal(theta, phi):
    return np.array([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)])


def angle_to_minimum_plane(sheet):
    """Angle (deg, 0-90) between the observed plane and the minimum-area candidate plane."""
    table = sheet.to_numpy()
    observed, candidates = table[0], table[1:]
    best = candidates[np.nanargmin(candidates[:, COL_AREA_CENTROID].astype(float))]
    cos_angle = abs(normal(best[COL_THETA], best[COL_PHI]) @ normal(observed[COL_THETA], observed[COL_PHI]))
    return np.degrees(np.arccos(np.clip(cos_angle, 0.0, 1.0)))


def collect(species, workbooks):
    rows = []
    for workbook in workbooks:
        for sheet_name, sheet in pd.read_excel(workbook, sheet_name=None).items():
            cell_id = sheet_name.split(".vtu")[0]
            rows.append({"species": species, "cell_id": cell_id, "angle_deg": angle_to_minimum_plane(sheet)})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--marchantia", type=Path, nargs="+", required=True)
    parser.add_argument("--arabidopsis", type=Path, nargs="+", required=True)
    parser.add_argument("--output", type=Path, default=HERE / "periclinal_angle_data.xlsx")
    args = parser.parse_args()

    data = pd.DataFrame(collect("Marchantia", args.marchantia) + collect("Arabidopsis", args.arabidopsis))

    with pd.ExcelWriter(args.output) as writer:
        data.to_excel(writer, sheet_name="data", index=False)
        SPECIES.to_excel(writer, sheet_name="species", index=False)

    print(data.groupby("species")["angle_deg"].describe().round(1).to_string())
    print(f"Saved {args.output}")


if __name__ == "__main__":
    main()
