"""New Fig. 4b,c density curves in slide coordinates (cm), on the existing axes of Fig4_assembled_editable.pptx.

Density as in plot_division_plane_vs_minimal.R: geom_density(bounds = c(0, Inf)) -> Gaussian KDE, bw.nrd0,
reflected at 0, evaluated over the combined data range (ggplot default trim = FALSE uses the full x range).
Axis mapping read from the existing tick marks:
  b: x0 1.474 cm, 26.56 cm / unit; y0 8.961 cm, 0.09124 cm / count
  c: x0 10.116 cm, 18.389 cm / unit; y0 8.961 cm, 0.27008 cm / count
Check: the same code applied to the current values must reproduce the current curve extents.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd

D = Path(__file__).resolve().parent
OLD = pd.read_csv(r"<local>/division_plane_data_long.csv")
NEW = pd.read_csv(D / "fig4_wall_metrics_recomputed.csv").drop(columns="stage").rename(columns={"group": "stage"})
AX = {"mean_curvature": dict(x0=1.474, sx=(2.802 - 1.474) / 0.05, y0=8.961, sy=(8.961 - 8.048) / 10, xend=7.973, ytop=6.138),
      "distance": dict(x0=10.116, sx=(11.955 - 10.116) / 0.1, y0=8.961, sy=(8.961 - 8.286) / 2.5, xend=16.616, ytop=6.138)}
GROUPS = ["2-cell", "4-cell epibasal", "4-cell hypobasal"]


def nrd0(x):
    s = min(np.std(x, ddof=1), np.subtract(*np.percentile(x, [75, 25])) / 1.34); return 0.9 * s * len(x) ** -0.2


def kde(x, g):
    h = nrd0(x); k = lambda t: np.exp(-0.5 * ((t[:, None] - x[None, :]) / h) ** 2).sum(1) / (len(x) * h * np.sqrt(2 * np.pi))
    return k(g) + k(-g)


def curves(df):
    out = {}
    for col, a in AX.items():
        g = np.linspace(0, df[col].max(), 512)
        for grp in GROUPS:
            d = kde(df.loc[df.stage == grp, col].to_numpy(), g)
            out[f"{col}|{grp}"] = dict(x=(a["x0"] + g * a["sx"]).tolist(), y=(a["y0"] - d * a["sy"]).tolist(), peak=float(d.max()),
                                      width_cm=float(g[-1] * a["sx"]), height_cm=float(d.max() * a["sy"]))
    return out


old, new = curves(OLD), curves(NEW)
print("check against current PPT shapes (b: W 5.895, H 2.688 / 0.991 / 1.670; c: W 5.895, H 2.688 / 2.294 / 1.655):")
for k in old:
    print(f"  {k:32s} current-data curve W {old[k]['width_cm']:.3f} H {old[k]['height_cm']:.3f}   |  new W {new[k]['width_cm']:.3f} H {new[k]['height_cm']:.3f}")
for col, a in AX.items():
    print(col, "new x max fits axis:", NEW[col].max() * a["sx"] + a["x0"] <= a["xend"], " new peak fits:",
          max(new[f'{col}|{g}']['peak'] for g in GROUPS) * a["sy"] <= a["y0"] - a["ytop"])
json.dump(new, open(D / "fig4_bc_new_curves.json", "w"))
