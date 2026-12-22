"""Build fig4e_data.xlsx from the raw simulation workbooks and cell-shape images.

You only need this script to regenerate the data file. To draw the figure,
run plot_fig4e.py, which reads fig4e_data.xlsx alone.

For each mother cell:
    delta = (A_closest - A_min) / rho
where
    A_closest : area of the candidate plane (through the mother-cell centroid)
                whose orientation is closest to the observed division plane
    A_min     : smallest area among all candidate planes
    rho       : (mother-cell volume in voxels) ** (2/3), so delta is dimensionless

beta is then fitted by least squares to the empirical cumulative distribution
of delta, using the cumulative distribution of p(delta) ~ 1 / (1 + exp(beta * delta))
normalised on [0, 1]. The 4-cell stage pools the upper and lower mother cells.

Usage:
    python make_fig4e_data.py --excel-2cell PATH --excel-4cell-upper PATH \
        --excel-4cell-lower PATH --shapes-2cell DIR --shapes-4cell DIR [--output PATH]
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy.optimize import curve_fit

HERE = Path(__file__).resolve().parent

# Column positions in each sheet of the simulation workbooks.
# Row 0 is the observed division plane; rows 1.. are the candidate planes.
COL_THETA, COL_PHI, COL_AREA_REAL, COL_AREA_CENTROID = 1, 2, 3, 4

N_CELLS_2CELL = 30
N_CELLS_4CELL = 24

# Labels that make up each 4-cell mother cell in the 4-daughter images.
MOTHER_LABELS_4CELL = {"upper": (1, 2), "lower": (3, 4)}

STAGE_STYLE = {
    "2cell": {"label": "2cell", "point_color": "blue", "path_color": "C0", "fit_color": "blue"},
    "4cell": {"label": "4cell", "point_color": "red", "path_color": "C1", "fit_color": "red"},
}


def angles_to_normals(theta, phi):
    """Unit normal vectors (N, 3) from polar angle theta and azimuth phi."""
    theta, phi = np.atleast_1d(theta), np.atleast_1d(phi)
    return np.column_stack((np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)))


def logistic_cdf(x, beta):
    """Cumulative distribution of p(x) ~ 1 / (1 + exp(beta * x)), normalised on [0, 1]."""
    def antiderivative(t):
        return t - np.log1p(np.exp(beta * t)) / beta

    return (antiderivative(x) - antiderivative(0.0)) / (antiderivative(1.0) - antiderivative(0.0))


def fit_beta(deltas):
    x = np.sort(deltas)
    ecdf = np.arange(1, len(x) + 1) / len(x)
    (beta,), _ = curve_fit(logistic_cdf, x, ecdf, p0=[10.0], bounds=(0, np.inf))
    return beta


def area_difference(excel_path, sheet_name, mother_volume):
    """Return (A_closest, A_min, delta) for one mother cell."""
    table = pd.read_excel(excel_path, sheet_name=sheet_name).to_numpy()
    observed, candidates = table[0], table[1:]

    areas = candidates[:, COL_AREA_CENTROID].astype(float)
    normals = angles_to_normals(candidates[:, COL_THETA].astype(float), candidates[:, COL_PHI].astype(float))
    observed_normal = angles_to_normals(float(observed[COL_THETA]), float(observed[COL_PHI]))[0]

    closest = np.argmax(np.abs(normals @ observed_normal))
    rho = np.cbrt(mother_volume) ** 2
    return areas[closest], areas.min(), (areas[closest] - areas.min()) / rho


def collect_2cell(excel_path, shape_dir):
    rows = []
    for i in range(1, N_CELLS_2CELL + 1):
        cell_id = f"2cell{i:02d}"
        volume = int(np.count_nonzero(tifffile.imread(shape_dir / f"{cell_id}_small_data")))
        rows.append(("2cell", cell_id, volume, *area_difference(excel_path, cell_id, volume)))
    return rows


def collect_4cell(excel_paths, shape_dir):
    rows = []
    for position, labels in MOTHER_LABELS_4CELL.items():
        for i in range(1, N_CELLS_4CELL + 1):
            sheet_name = f"4cell{i:02d}"
            image = tifffile.imread(shape_dir / f"{sheet_name}_4daughter_small_data")
            volume = int(np.isin(image, labels).sum())
            rows.append(("4cell", f"{sheet_name}_{position}", volume,
                         *area_difference(excel_paths[position], sheet_name, volume)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--excel-2cell", type=Path, required=True)
    parser.add_argument("--excel-4cell-upper", type=Path, required=True)
    parser.add_argument("--excel-4cell-lower", type=Path, required=True)
    parser.add_argument("--shapes-2cell", type=Path, required=True, help="Folder of 2cellNN_small_data images")
    parser.add_argument("--shapes-4cell", type=Path, required=True, help="Folder of 4cellNN_4daughter_small_data images")
    parser.add_argument("--output", type=Path, default=HERE / "fig4e_data.xlsx")
    args = parser.parse_args()

    rows = collect_2cell(args.excel_2cell, args.shapes_2cell)
    rows += collect_4cell({"upper": args.excel_4cell_upper, "lower": args.excel_4cell_lower}, args.shapes_4cell)
    data = pd.DataFrame(rows, columns=["stage", "cell_id", "mother_volume_voxels",
                                       "area_closest", "area_min", "delta"])

    fit_rows = []
    for stage, style in STAGE_STYLE.items():
        deltas = data.loc[data["stage"] == stage, "delta"].to_numpy()
        beta = fit_beta(deltas)
        fit_rows.append({"stage": stage, "n": len(deltas), "beta": beta, **style})
        print(f"{stage}: n = {len(deltas)}, beta = {beta:.6f}")
    fit = pd.DataFrame(fit_rows)

    with pd.ExcelWriter(args.output) as writer:
        data.to_excel(writer, sheet_name="data", index=False)
        fit.to_excel(writer, sheet_name="fit", index=False)
    print(f"Saved {args.output}")


if __name__ == "__main__":
    main()
