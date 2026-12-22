"""
Multi-view polarity check for ambiguous embryos.

For each requested embryo, produce one PNG with:
  - a row of side views ROTATED around the long axis (0..150 deg), so the cap shape
    can be judged from several sides;
  - a radius profile: mean perpendicular distance from the long axis vs axial
    position, which objectively shows which pole narrows (tapered).
Long axis = longest chord (same as compute_endcap_radius). Poles labelled with the
preliminary rule (tapered = Epibasal). Black line = long axis.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import compute_endcap_radius as M

COL_EPI = "#E69F00"
COL_HYP = "#0072B2"
OUTDIR = "verify_polarity"
CAP = M.CAP_FRACTION

SAMPLES = [
    "2 cell_251024_13_A1",
    "4 cell_251022_4_A1",
    "4 cell_251203_r15_A1",
    "8 cell_250909_5-1_AX",
    "8 cell_251203_f1_A1",
    "8 cell_251203_f8_A1",
]
ANGLES = [0, 30, 60, 90, 120, 150]

def basis(axis):
    a = axis / np.linalg.norm(axis)
    tmp = np.array([1.0, 0, 0]) if abs(a[0]) < 0.9 else np.array([0, 1.0, 0])
    u = np.cross(a, tmp); u /= np.linalg.norm(u)
    w = np.cross(a, u)
    return a, u, w

def perp_dist(Xc, axis, sel):
    p = Xc[sel]
    proj = np.outer(p @ axis, axis)
    return np.linalg.norm(p - proj, axis=1)

def render(name):
    pts = M.read_vertices(M.find_mesh(name))
    c = pts.mean(0); Xc = pts - c
    axis, _, _ = M.long_axis(pts)
    a, u, w = basis(axis)
    t = Xc @ a
    L = t.max() - t.min(); cap = CAP * L
    t0, t1 = t.min(), t.max()
    selL = t <= t0 + cap; selR = t >= t1 - cap
    rL = perp_dist(Xc, a, selL).mean()
    rR = perp_dist(Xc, a, selR).mean()
    L_is_epi = rL <= rR  # tapered (smaller) = Epi ; left pole = t.min

    fig = plt.figure(figsize=(len(ANGLES) * 2.0, 4.6))
    gs = fig.add_gridspec(2, len(ANGLES), height_ratios=[2.1, 1.0], hspace=0.45)

    # ---- rotated side views ----
    for k, ang in enumerate(ANGLES):
        ax = fig.add_subplot(gs[0, k])
        rad = np.deg2rad(ang)
        d = np.cos(rad) * u + np.sin(rad) * w
        x = Xc @ a; y = Xc @ d
        ax.scatter(x, y, s=0.5, c="0.45", alpha=0.13, linewidths=0, rasterized=True)
        ax.plot([t0, t1], [0, 0], "-", color="k", lw=0.8)
        ax.axvspan(t0, t0 + cap, color="0.9", zorder=0)
        ax.axvspan(t1 - cap, t1, color="0.9", zorder=0)
        # pole markers
        labL = ("Epi" if L_is_epi else "Hyp", COL_EPI if L_is_epi else COL_HYP)
        labR = ("Hyp" if L_is_epi else "Epi", COL_HYP if L_is_epi else COL_EPI)
        ax.scatter([t0], [0], s=16, c=labL[1], edgecolors="k", linewidths=0.3, zorder=5)
        ax.scatter([t1], [0], s=16, c=labR[1], edgecolors="k", linewidths=0.3, zorder=5)
        ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_title(f"{ang}°", fontsize=7)

    # ---- radius profile ----
    axp = fig.add_subplot(gs[1, :])
    nb = 40
    edges = np.linspace(t0, t1, nb + 1)
    mid = 0.5 * (edges[:-1] + edges[1:])
    prof = np.full(nb, np.nan)
    allperp = perp_dist(Xc, a, np.ones(len(Xc), bool))
    for b in range(nb):
        m = (t >= edges[b]) & (t < edges[b + 1])
        if m.sum() > 5:
            prof[b] = allperp[m].mean()
    axp.plot(mid, prof, "-", color="0.2", lw=1.2)
    axp.axvspan(t0, t0 + cap, color="0.9"); axp.axvspan(t1 - cap, t1, color="0.9")
    # color the pole ticks
    axp.scatter([t0], [rL], s=26, c=(COL_EPI if L_is_epi else COL_HYP), edgecolors="k", linewidths=0.3, zorder=5)
    axp.scatter([t1], [rR], s=26, c=(COL_HYP if L_is_epi else COL_EPI), edgecolors="k", linewidths=0.3, zorder=5)
    axp.annotate(f"{'Epi' if L_is_epi else 'Hyp'} R={rL:.1f}", (t0, rL),
                 xytext=(4, 4), textcoords="offset points", fontsize=8,
                 color=(COL_EPI if L_is_epi else COL_HYP), fontweight="bold")
    axp.annotate(f"{'Hyp' if L_is_epi else 'Epi'} R={rR:.1f}", (t1, rR),
                 xytext=(-4, 4), textcoords="offset points", ha="right", fontsize=8,
                 color=(COL_HYP if L_is_epi else COL_EPI), fontweight="bold")
    axp.set_xlabel("position along long axis (µm)", fontsize=8)
    axp.set_ylabel("radius (µm)", fontsize=8)
    axp.tick_params(labelsize=7)
    for s in ("top", "right"):
        axp.spines[s].set_visible(False)

    fig.suptitle(f"{name}   (rotated views around long axis + radius profile)  "
                 f"preliminary: tapered=Epibasal", fontsize=10, y=0.99)
    out = os.path.join(OUTDIR, "multiview_" + name.replace(" ", "").replace("/", "_") + ".png")
    fig.savefig(out, dpi=200, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print("wrote", out)

if __name__ == "__main__":
    os.makedirs(OUTDIR, exist_ok=True)
    for nm in SAMPLES:
        render(nm)
