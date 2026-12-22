"""
Supplemental gallery of all embryo end-cap shapes.

Every embryo is drawn as a side-view silhouette (projected onto the long axis and
its widest perpendicular direction), with the long axis = longest chord
(see compute_endcap_radius.py).  Each embryo is oriented so the EPIBASAL pole is
always on the LEFT, for easy comparison.  Pole markers give the measured 10%
end-cap radius (Epibasal = orange, Hypobasal = blue).

Outputs, per stage, in PNG / PDF / SVG:
    supplemental_endcap_gallery/endcap_gallery_<stage>.{png,pdf,svg}
"""
import os, math, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

import compute_endcap_radius as M

# Times New Roman, 8 pt, to match the main figures (falls back to serif if absent)
plt.rcParams["font.family"] = ["Times New Roman", "serif"]
plt.rcParams["font.size"] = 8
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["pdf.fonttype"] = 42

FIG_WIDTH_MM = 169.0   # 16.9 cm (double-column)

COL_EPI = "#E69F00"   # Epibasal (tapered)
COL_HYP = "#0072B2"   # Hypobasal (rounded)
OUTDIR = "supplemental_endcap_gallery"
CAP = M.CAP_FRACTION
SCALEBAR_UM = 20.0

def panel(ax, name, label):
    pts = M.read_vertices(M.find_mesh(name))
    c = pts.mean(0); Xc = pts - c
    axis, _, _ = M.long_axis(pts)
    # widest perpendicular direction for the in-plane view
    resid = Xc - np.outer(Xc @ axis, axis)
    wv, vv = np.linalg.eigh(np.cov(resid.T))
    perp = vv[:, np.argmax(wv)]
    x = Xc @ axis; y = Xc @ perp
    t0, t1 = x.min(), x.max(); L = t1 - t0; cap = CAP * L

    def rad(sel):
        p = Xc[sel]; proj = np.outer(p @ axis, axis)
        return np.linalg.norm(p - proj, axis=1).mean()
    rL = rad(x <= t0 + cap); rR = rad(x >= t1 - cap)
    # orient Epibasal (smaller R = tapered) to the LEFT
    if rR < rL:
        x = -x; rL, rR = rR, rL
    t0, t1 = x.min(), x.max()

    ax.scatter(x, y, s=0.5, c="0.45", alpha=0.13, linewidths=0, rasterized=True)
    ax.plot([t0, t1], [0, 0], "-", color="k", lw=0.8)
    ax.axvspan(t0, t0 + cap, color="0.9", zorder=0)
    ax.axvspan(t1 - cap, t1, color="0.9", zorder=0)
    # left = Epibasal (orange), right = Hypobasal (blue)
    ax.scatter([t0], [0], s=18, c=COL_EPI, edgecolors="k", linewidths=0.3, zorder=5)
    ax.scatter([t1], [0], s=18, c=COL_HYP, edgecolors="k", linewidths=0.3, zorder=5)
    ax.annotate(f"Epi\nR={rL:.1f}", (t0, 0), xytext=(0, -13), textcoords="offset points",
                ha="center", va="top", fontsize=8, color=COL_EPI, fontweight="bold")
    ax.annotate(f"Hyp\nR={rR:.1f}", (t1, 0), xytext=(0, 13), textcoords="offset points",
                ha="center", va="bottom", fontsize=8, color=COL_HYP, fontweight="bold")
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title(str(label), fontsize=8)

def gallery(stage, names):
    n = len(names); ncol = 6; nrow = math.ceil(n / ncol)
    w_in = FIG_WIDTH_MM / 25.4
    rowh = w_in / ncol * 1.15           # keep panels ~square-ish with label room
    fig, axes = plt.subplots(nrow, ncol, figsize=(w_in, nrow * rowh))
    axes = np.atleast_1d(axes).ravel()
    for a in axes:
        a.axis("off")
    for i, (a, nm) in enumerate(zip(axes, names), start=1):
        a.axis("on"); panel(a, nm, i)
    leg = [Patch(facecolor=COL_EPI, label="Epibasal (left)"),
           Patch(facecolor=COL_HYP, label="Hypobasal (right)")]
    fig.suptitle(f"{stage}  (n = {n})", y=0.998, fontsize=8, fontweight="bold")
    fig.legend(handles=leg, loc="upper center", ncol=2, fontsize=8, frameon=False,
               bbox_to_anchor=(0.5, 0.972))
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    for ext in ("png", "pdf", "svg"):
        out = os.path.join(OUTDIR, f"endcap_gallery_{stage}.{ext}")
        fig.savefig(out, dpi=600 if ext == "png" else None, facecolor="white")
        print("wrote", out)
    plt.close(fig)

def main():
    os.makedirs(OUTDIR, exist_ok=True)
    rows = list(csv.DictReader(open(M.REF_CSV)))
    by_stage = {"2cell": [], "4cell": [], "8cell": []}
    for r in rows:
        nm = r["embryo"].replace("_aligned", "")
        if nm == "8 cell_251022_1_A1_dup1":
            continue
        by_stage[r["stage"]].append(nm)
    for stage, names in by_stage.items():
        gallery(stage, names)

if __name__ == "__main__":
    main()
