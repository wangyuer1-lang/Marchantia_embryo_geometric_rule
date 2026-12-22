import csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from teardrop_model import profile_fn, area_curve, centroid_z
plt.rcParams.update({"font.family": ["Times New Roman", "serif"], "font.size": 8, "svg.fonttype": "none", "pdf.fonttype": 42,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
th_deg = np.arange(0, 91, 1); th = np.deg2rad(th_deg)
real = list(csv.DictReader(open("real_2cell_profiles.csv")))
asp_r = np.array([float(r["aspect"]) for r in real]); tau_r = np.array([float(r["taper"]) for r in real])
curves = np.load("real_2cell_area_curves.npy")
TAU = float(np.median(tau_r))
ASPS = [1.2, float(np.round(np.median(asp_r), 2)), 1.7, 2.2]
cols = ["#2b8cbe", "#000000", "#e08214", "#b2182b"]

fig = plt.figure(figsize=(169/25.4, 62/25.4))
gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.25, 1.25], wspace=0.5, left=0.03, right=0.9, bottom=0.2, top=0.86)

# (a) shapes
ax = fig.add_subplot(gs[0]); ax.set_aspect("equal"); ax.axis("off")
x0 = 0
for asp, c in zip(ASPS, cols):
    z, r = profile_fn(asp, TAU); zc = centroid_z(z, r)
    # draw with long axis vertical, blunt end up
    ax.fill_betweenx(z, x0 - r, x0 + r, color="0.92", lw=0)
    ax.plot(x0 + r, z, color=c, lw=0.9); ax.plot(x0 - r, z, color=c, lw=0.9)
    ax.plot([x0 - 1, x0 + 1], [zc, zc], color="0.35", lw=0.6, ls="--")
    ax.plot(x0, zc, "o", ms=2.2, color="k")
    ax.text(x0, -2.5, f"{asp:g}", ha="center", va="top", color=c)
    x0 += 2.35
ax.text(x0/2 - 1.2, -3.1, "Aspect ratio", ha="center", va="top")
ax.set_xlim(-1.2, x0 - 1.1); ax.set_ylim(-3.6, 2.4)

# (b) area vs tilt
ax = fig.add_subplot(gs[1])
q1, md, q3 = np.percentile(curves, [25, 50, 75], axis=0)
ax.fill_between(th_deg, q1, q3, color="0.82", lw=0, label="Real 2-cell, IQR")
ax.plot(th_deg, md, color="0.45", lw=1.4, label=f"Real 2-cell, median (n = {len(curves)})")
for asp, c in zip(ASPS, cols):
    z, r = profile_fn(asp, TAU); a = area_curve(z, r, th); ax.plot(th_deg, a / a[0], color=c, lw=0.9, label=f"Model, aspect {asp:g}")
ax.axhline(1.05, color="0.5", lw=0.5, ls=":")
ax.set_xlim(0, 90); ax.set_xticks([0, 30, 60, 90]); ax.set_ylim(0.98, 2.3)
ax.set_xlabel("Tilt of the plane from transverse (°)"); ax.set_ylabel("Section area / transverse section area")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, fontsize=6.5, loc="upper left", handlelength=1.6)

# (c) map
ax = fig.add_subplot(gs[2])
A = np.linspace(1.0, 2.2, 49); T = np.linspace(0, 0.5, 26); W = np.zeros((len(T), len(A)))
for i, t in enumerate(T):
    for j, a_ in enumerate(A):
        z, r = profile_fn(a_, t); c_ = area_curve(z, r, np.deg2rad([0, 30]))
        W[i, j] = c_[1] / c_[0]
pc = ax.pcolormesh(A, T, W, cmap="Greys", shading="auto", vmin=1.0, vmax=1.15)
cs = ax.contour(A, T, W, levels=[1.02, 1.05, 1.08, 1.11], colors="k", linewidths=0.5)
ax.clabel(cs, fmt="%.2f", fontsize=6)
ax.scatter(asp_r, tau_r, s=9, facecolor="#0072B2", edgecolor="white", linewidths=0.4, zorder=5)
ax.set_xlabel("Aspect ratio"); ax.set_ylabel("Taper")
cb = fig.colorbar(pc, ax=ax, fraction=0.05, pad=0.03); cb.set_label("Area at 30° tilt / transverse area", fontsize=7); cb.outline.set_linewidth(0.5)
for lab, axx in zip("abc", fig.axes[:3]):
    fig.text(axx.get_position().x0 - (0.0 if lab == "a" else 0.055), 0.95, f"({lab})", fontweight="bold", va="top")
for ext in ("png", "pdf", "svg"):
    fig.savefig(f"FigS2_teardrop_section_area.{ext}", dpi=600 if ext == "png" else None, facecolor="white")
print("TAU", TAU, "ASPS", ASPS)
