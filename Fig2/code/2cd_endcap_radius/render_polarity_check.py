"""
Render one side-view per embryo (projected onto the PC1-PC2 plane) for manual inspection, to let one
verify the preliminary polarity assignment (tapered = Epibasal).

Each panel:
  - grey: embryo mesh vertices (sub-sampled) in the PC1(x)-PC2(y) frame
  - black line: PC1 long axis
  - shaded bands: the two 10% axial end-cap windows
  - orange label = pole currently called Epibasal (tapered), with R
  - blue   label = pole currently called Hypobasal (rounded), with R
Panels are tiled per stage into one PNG each, so one can scan all embryos
and fill the `verified` column (ok / flip) in endcap_radius_pca_per_embryo.csv.
"""
import os, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

import compute_endcap_radius as M

COL_EPI = "#E69F00"   # tapered
COL_HYP = "#0072B2"   # rounded
OUTDIR = "verify_polarity"
CAP = M.CAP_FRACTION
RNG = np.random.default_rng(0)

def panel(ax, name, path):
    pts = M.read_vertices(path)
    c = pts.mean(0)
    X = pts - c
    pc1, _, _ = M.long_axis(pts)              # long axis = longest chord
    # in-plane width axis: widest direction perpendicular to the long axis
    resid = X - np.outer(X @ pc1, pc1)
    wv, vv = np.linalg.eigh(np.cov(resid.T))
    pc2 = vv[:, np.argmax(wv)]
    x = X @ pc1; y = X @ pc2
    L = x.max() - x.min(); cap = CAP * L
    # filled silhouette: all vertices, small + translucent so the egg shape/taper shows
    ax.scatter(x, y, s=0.6, c="0.45", linewidths=0, alpha=0.15, rasterized=True)
    ax.plot([x.min(), x.max()], [0, 0], "-", color="k", lw=0.8)
    # cap bands
    ax.axvspan(x.min(), x.min() + cap, color="0.9", zorder=0)
    ax.axvspan(x.max() - cap, x.max(), color="0.9", zorder=0)
    # radii at each pole (mean perp dist = mean |y'| using full 3D perp)
    def rad(sel):
        p = X[sel]; proj = np.outer(p @ pc1, pc1)
        return np.linalg.norm(p - proj, axis=1).mean()
    selL = x <= x.min() + cap; selR = x >= x.max() - cap
    rL, rR = rad(selL), rad(selR)
    # left pole = x.min, right pole = x.max ; tapered(smaller R)=Epi
    L_is_epi = rL <= rR
    labL = ("Epi" if L_is_epi else "Hyp", COL_EPI if L_is_epi else COL_HYP, rL)
    labR = ("Hyp" if L_is_epi else "Epi", COL_HYP if L_is_epi else COL_EPI, rR)
    for xx, ha, (txt, col, r) in ((x.min(), "left", labL), (x.max(), "right", labR)):
        ax.scatter([xx], [0], s=18, c=col, zorder=5, edgecolors="k", linewidths=0.3)
        ax.annotate(f"{txt}\nR={r:.1f}", (xx, 0),
                    xytext=(0, -14 if ha == "left" else 14), textcoords="offset points",
                    ha="center", va="top" if ha == "left" else "bottom",
                    fontsize=6, color=col, fontweight="bold")
    ax.set_aspect("equal")
    ax.set_title(name.replace("_A1", "").replace("_AX", ""), fontsize=6)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)

def main():
    os.makedirs(OUTDIR, exist_ok=True)
    import csv
    rows = list(csv.DictReader(open(M.REF_CSV)))
    by_stage = {"2cell": [], "4cell": [], "8cell": []}
    for r in rows:
        nm = r["embryo"].replace("_aligned", "")
        if nm == "8 cell_251022_1_A1_dup1":
            continue
        by_stage[r["stage"]].append(nm)
    for stage, names in by_stage.items():
        n = len(names); ncol = 6; nrow = math.ceil(n / ncol)
        fig, axes = plt.subplots(nrow, ncol, figsize=(ncol * 2.0, nrow * 1.7))
        axes = np.atleast_1d(axes).ravel()
        for ax in axes:
            ax.axis("off")
        for ax, nm in zip(axes, names):
            ax.axis("on")
            panel(ax, nm, M.find_mesh(nm))
        leg = [Patch(facecolor=COL_EPI, label="Epibasal (tapered, smaller R)"),
               Patch(facecolor=COL_HYP, label="Hypobasal (rounded, larger R)")]
        fig.suptitle(f"{stage}  (n={n})  — preliminary: tapered = Epibasal;  verify each and mark ok/flip",
                     y=0.998, fontsize=10)
        fig.legend(handles=leg, loc="upper center", ncol=2, fontsize=8,
                   frameon=False, bbox_to_anchor=(0.5, 0.975))
        fig.tight_layout(rect=[0, 0, 1, 0.93])
        out = os.path.join(OUTDIR, f"polarity_check_{stage}.png")
        fig.savefig(out, dpi=200, facecolor="white")
        plt.close(fig)
        print("wrote", out)

if __name__ == "__main__":
    main()
