import csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc
from teardrop_model import profile_fn, area_curve, centroid_z
plt.rcParams.update({"font.family": ["Times New Roman", "serif"], "font.size": 8, "svg.fonttype": "none", "pdf.fonttype": 42,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
th_deg = np.arange(0, 91, 1); th = np.deg2rad(th_deg)
curves = np.load("real_2cell_area_curves.npy"); q1, md, q3 = np.percentile(curves, [25, 50, 75], axis=0)
EMB, LONG = "#1b7837", "#b2182b"; CUT = {0: "#2166ac", 30: "#e08214", 90: "#7b3294"}
def silhouette(ax, aspect, x0, y0, s, color, cut=True):
    z, r = profile_fn(aspect, 0.17); zc = centroid_z(z, r)
    ax.fill_betweenx(y0 + s*(z - zc), x0 - s*r, x0 + s*r, color="0.93", lw=0, zorder=4)
    ax.plot(x0 + s*r, y0 + s*(z - zc), color=color, lw=0.9, zorder=5); ax.plot(x0 - s*r, y0 + s*(z - zc), color=color, lw=0.9, zorder=5)
    return z, r, zc
fig = plt.figure(figsize=(169/25.4, 64/25.4))
gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.1, 0.95], wspace=0.38, left=0.01, right=0.93, bottom=0.17, top=0.86)
# ---- (a) cutting through the centroid at tilt theta ----
ax = fig.add_subplot(gs[0]); ax.set_aspect("equal"); ax.axis("off")
z, r, zc = silhouette(ax, 1.37, 0, 0, 1.0, "k")
for deg in (0, 30, 90):
    t = np.deg2rad(deg); d = np.array([np.cos(t), np.sin(t)]); s = np.linspace(-3, 3, 6001)
    x = s*d[0]; zz = s*d[1]; m = np.abs(x) <= np.interp(zz + zc, z, r, left=0, right=0)
    ax.plot(x[m], zz[m], color=CUT[deg], lw=1.5, zorder=6)
    ax.text(x[m][-1] + (0 if deg == 90 else 0.07), zz[m][-1] + (0.08 if deg == 90 else 0), f"θ = {deg}°", color=CUT[deg], va=("bottom" if deg == 90 else "center"), ha=("center" if deg == 90 else "left"), fontsize=7.5)
ax.add_patch(Arc((0, 0), 0.9, 0.9, theta1=0, theta2=30, color="k", lw=0.6, zorder=7)); ax.text(0.5, 0.12, "θ", fontsize=7, zorder=7)
ax.plot(0, 0, "o", ms=3, color="k", zorder=8)
ax.set_xlim(-1.15, 2.1); ax.set_ylim(-1.5, 1.75)
ax.set_title("Planes through the centroid,\ntilted by θ from transverse", fontsize=7.5)
# ---- (b) area vs theta ----
ax = fig.add_subplot(gs[1])
zL, rL = profile_fn(2.2, 0.17); aL = area_curve(zL, rL, th); aL = aL/aL[0]
ax.fill_between(th_deg, q1, q3, color=EMB, alpha=0.25, lw=0); ax.plot(th_deg, md, color=EMB, lw=1.4); ax.plot(th_deg, aL, color=LONG, lw=1.0, ls="--")
for deg in (0, 30, 90): ax.plot(deg, md[deg], "o", ms=4, color=CUT[deg], zorder=6, clip_on=False)
ax.set_xlim(0, 90); ax.set_xticks([0, 30, 60, 90]); ax.set_ylim(0.95, 2.3)
ax.set_xlabel("Tilt θ (°)"); ax.set_ylabel("Section area / transverse area"); ax.spines[["top", "right"]].set_visible(False)
ax.set_title("Area of the cut against θ", fontsize=7.5)
# silhouettes as legends for the two curves
for (x0, y0, w, h), asp, col, lab, tx, ty in (((0.08, 0.55, 0.12, 0.36), 2.2, LONG, "Elongated shape", 0.21, 0.73),
                                             ((0.80, 0.0, 0.09, 0.17), 1.37, EMB, "2-cell embryos", 0.79, 0.085)):
    ins = ax.inset_axes([x0, y0, w, h]); ins.set_aspect("equal"); ins.axis("off"); silhouette(ins, asp, 0, 0, 1.0, col)
    ins.set_xlim(-1.1, 1.1); ins.set_ylim(-2.6 if asp > 2 else -1.6, 2.6 if asp > 2 else 1.6)
    ax.text(tx, ty, lab, color=col, transform=ax.transAxes, ha="right" if asp < 2 else "left", va="center", fontsize=7)
# ---- (c) full landscape for one embryo ----
B = list(csv.DictReader(open("basins_full.csv"))); maps = np.load("landscape_full_maps.npy", allow_pickle=True).item()
single = [b for b in B if b["n_basins"] == "1"]; mm = np.median([float(b["max_over_min"]) for b in single])
rep = min(single, key=lambda b: abs(float(b["max_over_min"]) - mm))["embryo"]; A = maps[rep]
THg = np.arange(0, 91, 3); PHg = np.deg2rad(np.arange(0, 360, 3))
axc = fig.add_subplot(gs[2], projection="polar")
pc = axc.pcolormesh(np.r_[PHg, 2*np.pi], THg, np.c_[A, A[:, :1]], shading="gouraud", cmap="viridis_r", vmin=1, vmax=1.5)
i, j = np.unravel_index(A.argmin(), A.shape); axc.plot(PHg[j], THg[i], "w*", ms=6, mec="k", mew=0.4)
axc.set_ylim(0, 90); axc.set_yticks([30, 60, 90]); axc.set_yticklabels(["30°", "60°", "90°"], fontsize=6); axc.set_xticks([]); axc.grid(lw=0.3, color="w")
axc.set_title("All planes through the centroid\n(centre: θ = 0°; edge: θ = 90°)", fontsize=7.5, pad=6)
cb = fig.colorbar(pc, ax=axc, fraction=0.05, pad=0.1, shrink=0.75); cb.set_label("Area / minimum area", fontsize=7); cb.ax.tick_params(labelsize=6); cb.outline.set_linewidth(0.5)
axs = fig.axes
fig.text(0.01, 0.97, "(a)", fontweight="bold", va="top"); fig.text(axs[1].get_position().x0 - 0.06, 0.97, "(b)", fontweight="bold", va="top"); fig.text(axc.get_position().x0 - 0.02, 0.97, "(c)", fontweight="bold", va="top")
for ext in ("png", "pdf", "svg"): fig.savefig(f"FigS3_teardrop_section_area.{ext}", dpi=600 if ext == "png" else None, facecolor="white")
print("rep", rep)
