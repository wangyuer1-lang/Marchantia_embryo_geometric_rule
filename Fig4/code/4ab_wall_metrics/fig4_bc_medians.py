"""Median lines for Fig. 4b,c (as in Fig. 5b,c): vertical line at each group's median, from the x axis up to its
density curve. Same data, KDE and slide-cm axis mapping as fig4_bc_curves.py; writes fig4_bc_medians.json."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from fig4_bc_curves import NEW, AX, GROUPS, kde

D = Path(__file__).resolve().parent
out = []
for col, a in AX.items():
    for grp in GROUPS:
        v = NEW.loc[NEW.stage == grp, col].to_numpy()
        med = float(np.median(v)); d = float(kde(v, np.array([med]))[0])
        out.append(dict(panel="b" if col == "mean_curvature" else "c", group=grp, median=med, n=len(v),
                        x=a["x0"] + med * a["sx"], y_top=a["y0"] - d * a["sy"], y_bottom=a["y0"]))
        print(f"{col:15s} {grp:17s} n={len(v):3d} median={med:.4f}  x={out[-1]['x']:.3f} cm  top={out[-1]['y_top']:.3f} cm")
json.dump(out, open(D / "fig4_bc_medians.json", "w"), indent=1)
