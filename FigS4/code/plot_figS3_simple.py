import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from teardrop_model import profile_fn, area_curve, centroid_z
plt.rcParams.update({"font.family": ["Times New Roman", "serif"], "font.size": 8, "svg.fonttype": "none", "pdf.fonttype": 42,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
th_deg = np.arange(0, 91, 1); th = np.deg2rad(th_deg)
curves = np.load("real_2cell_area_curves.npy"); q1, md, q3 = np.percentile(curves, [25, 50, 75], axis=0)
EMB, LONG = "#1b7837", "#b2182b"
fig = plt.figure(figsize=(169/25.4, 60/25.4))
gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.05, 0.95], wspace=0.35, left=0.01, right=0.92, bottom=0.18, top=0.9)
# (a) one embryo-like shape (median aspect 1.37, taper 0.17) cut through the centroid at 0, 30 and 90 deg
ax = fig.add_subplot(gs[0]); ax.set_aspect("equal"); ax.axis("off")
z, r = profile_fn(1.37, 0.17); zc = centroid_z(z, r)
ax.fill_betweenx(z, -r, r, color="0.93", lw=0); ax.plot(r, z, "k", lw=0.9); ax.plot(-r, z, "k", lw=0.9)
cols = ["#2166ac", "#e08214", "#7b3294"]
for deg, c in zip([0, 30, 90], cols):
    t = np.deg2rad(deg); d = np.array([np.cos(t), np.sin(t)])           # direction of the cut in side view
    s = np.linspace(-3, 3, 6001); x = s*d[0]; zz = zc + s*d[1]
    inside = np.abs(x) <= np.interp(zz, z, r, left=0, right=0)
    xs, zs = x[inside], zz[inside]
    ax.plot(xs, zs, color=c, lw=1.4)
    ratio = md[deg]; xe, ze = xs[-1], zs[-1]
    ax.text(xe + 0.08, ze + (0.05 if deg else 0), f"{deg}°: ×{ratio:.2f}", color=c, ha="left", va="center")
ax.plot(0, zc, "o", ms=3, color="k")
ax.set_xlim(-1.3, 2.4); ax.set_ylim(-1.55, 1.55)
ax.text(0.55, -1.5, "Cuts through the centroid;\n× = area relative to the transverse cut\n(median of 2-cell embryos)", ha="center", va="top", fontsize=7)
# (b) area vs tilt: real embryos vs an elongated shape
ax = fig.add_subplot(gs[1])
zL, rL = profile_fn(2.2, 0.17); aL = area_curve(zL, rL, th); aL = aL/aL[0]
ax.fill_between(th_deg, q1, q3, color=EMB, alpha=0.25, lw=0)
ax.plot(th_deg, md, color=EMB, lw=1.4); ax.plot(th_deg, aL, color=LONG, lw=1.0, ls="--")
ax.text(89, 1.2, f"2-cell embryos\n(n = {len(curves)})", color=EMB, ha="right", va="top")
ax.text(57, 1.8, "Elongated shape\n(aspect ratio 2.2)", color=LONG, ha="right", va="center")
ax.set_xlim(0, 90); ax.set_xticks([0, 30, 60, 90]); ax.set_ylim(0.95, 2.3)
ax.set_xlabel("Tilt of the cut from transverse (°)"); ax.set_ylabel("Section area / transverse section area")
ax.spines[["top", "right"]].set_visible(False)
axb = ax
# (c) full area landscape of a representative embryo (single basin, median max/min)
import csv as _csv
B = list(_csv.DictReader(open("basins_full.csv"))); maps = np.load("landscape_full_maps.npy", allow_pickle=True).item()
single = [b for b in B if b["n_basins"] == "1"]; mm = np.median([float(b["max_over_min"]) for b in single])
rep = min(single, key=lambda b: abs(float(b["max_over_min"]) - mm))["embryo"]; A = maps[rep]
THg = np.arange(0, 91, 3); PHg = np.deg2rad(np.arange(0, 360, 3))
axc = fig.add_subplot(gs[2], projection="polar")
PHe = np.r_[PHg, 2*np.pi]; Ae = np.c_[A, A[:, :1]]
pc = axc.pcolormesh(PHe, THg, Ae, shading="gouraud", cmap="viridis_r", vmin=1, vmax=1.5)
i, j = np.unravel_index(A.argmin(), A.shape); axc.plot(PHg[j], THg[i], "w*", ms=6, mec="k", mew=0.4)
axc.set_ylim(0, 90); axc.set_yticks([30, 60, 90]); axc.set_yticklabels(["30°", "60°", "90°"], fontsize=6); axc.set_xticks([]); axc.grid(lw=0.3, color="w")
axc.set_title("All planes through the centroid\n(centre: transverse; edge: longitudinal)", fontsize=7, pad=4)
cb = fig.colorbar(pc, ax=axc, fraction=0.05, pad=0.08, shrink=0.75); cb.set_label("Area / minimum area", fontsize=7); cb.ax.tick_params(labelsize=6); cb.outline.set_linewidth(0.5)
nb1 = sum(b["n_basins"] == "1" for b in B)
axc.text(0.5, -0.12, f"One minimum-area region in {nb1} of {len(B)} embryos", transform=axc.transAxes, ha="center", va="top", fontsize=7)
fig.text(0.01, 0.97, "(a)", fontweight="bold", va="top"); fig.text(axb.get_position().x0 - 0.07, 0.97, "(b)", fontweight="bold", va="top"); fig.text(axc.get_position().x0 - 0.03, 0.97, "(c)", fontweight="bold", va="top")
print("representative", rep)
for ext in ("png", "pdf", "svg"): fig.savefig(f"FigS3_teardrop_section_area.{ext}", dpi=600 if ext == "png" else None, facecolor="white")
print("real median at 0/30/90:", md[0].round(3), md[30].round(3), md[90].round(3), "| elongated at 30/90:", aL[30].round(3), aL[90].round(3))
