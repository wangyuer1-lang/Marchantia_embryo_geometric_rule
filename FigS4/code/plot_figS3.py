import csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from teardrop_model import profile_fn, area_curve, centroid_z
plt.rcParams.update({"font.family": ["Times New Roman", "serif"], "font.size": 8, "svg.fonttype": "none", "pdf.fonttype": 42,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
th_deg = np.arange(0, 91, 1); th = np.deg2rad(th_deg)
real = list(csv.DictReader(open("real_2cell_profiles.csv")))
asp_r = np.array([float(r["aspect"]) for r in real]); tau_r = np.array([float(r["taper"]) for r in real])
curves = np.load("real_2cell_area_curves.npy")
TAU = float(np.median(tau_r)); ASPS = [1.2, float(np.round(np.median(asp_r), 2)), 1.7, 2.2]
cols = ["#2b8cbe", "#000000", "#e08214", "#b2182b"]
CEN, EQV = "0.3", "#7b3294"
def half_volume_z(z, r):
    a = np.pi*r**2; V = np.r_[0, np.cumsum((a[1:]+a[:-1])/2*np.diff(z))]; return np.interp(V[-1]/2, V, z)
fig = plt.figure(figsize=(169/25.4, 64/25.4))
gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.2, 1.2], wspace=0.42, left=0.03, right=0.97, bottom=0.22, top=0.84)
# (a) shapes with centroid plane and equal-volume plane
ax = fig.add_subplot(gs[0]); ax.set_aspect("equal"); ax.axis("off"); x0 = 0
for asp, c in zip(ASPS, cols):
    z, r = profile_fn(asp, TAU); zc = centroid_z(z, r); zh = half_volume_z(z, r)
    ax.fill_betweenx(z, x0 - r, x0 + r, color="0.93", lw=0)
    ax.plot(x0 + r, z, color=c, lw=0.9); ax.plot(x0 - r, z, color=c, lw=0.9)
    ax.plot([x0 - 1, x0 + 1], [zc, zc], color=CEN, lw=0.7, ls="--")
    ax.plot([x0 - 1, x0 + 1], [zh, zh], color=EQV, lw=0.7, ls=":")
    ax.plot(x0, zc, "o", ms=2.0, color="k")
    ax.text(x0, -2.5, f"{asp:g}", ha="center", va="top", color=c); x0 += 2.35
ax.text(x0/2 - 1.2, -3.1, "Aspect ratio", ha="center", va="top")
ax.set_xlim(-1.2, x0 - 1.1); ax.set_ylim(-3.6, 2.4)
# (b) area vs tilt through the centroid
ax = fig.add_subplot(gs[1])
q1, md, q3 = np.percentile(curves, [25, 50, 75], axis=0)
ax.fill_between(th_deg, q1, q3, color="0.82", lw=0, label="Real 2-cell, IQR")
ax.plot(th_deg, md, color="0.45", lw=1.4, label=f"Real 2-cell, median (n = {len(curves)})")
for asp, c in zip(ASPS, cols):
    z, r = profile_fn(asp, TAU); a = area_curve(z, r, th); ax.plot(th_deg, a/a[0], color=c, lw=0.9, label=f"Model, aspect {asp:g}")
ax.axhline(1.05, color="0.5", lw=0.5, ls=":")
ax.set_xlim(0, 90); ax.set_xticks([0, 30, 60, 90]); ax.set_ylim(0.98, 2.3)
ax.set_xlabel("Tilt of the plane from transverse (°)"); ax.set_ylabel("Section area / transverse section area")
ax.set_title("Planes through the centroid", fontsize=8); ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, fontsize=6.5, loc="upper left", handlelength=1.6)
# (c) transverse area along the axis, real embryos
ax = fig.add_subplot(gs[2])
P = np.load("axial_area_profiles.npy"); U = np.linspace(0, 1, P.shape[1])
pl = list(csv.DictReader(open("axial_planes_2cell.csv")))
uc = np.array([float(x["u_centroid"]) for x in pl]); uh = np.array([float(x["u_equal_volume"]) for x in pl])
q1, md, q3 = np.percentile(P, [25, 50, 75], axis=0)
ax.fill_between(U, q1, q3, color="0.82", lw=0); ax.plot(U, md, color="0.45", lw=1.4)
ax.axvline(np.median(uc), color=CEN, lw=0.8, ls="--"); ax.axvline(np.median(uh), color=EQV, lw=0.8, ls=":")
ax.set_xlim(0, 1); ax.set_ylim(0, 1.15); ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(["0\nTapered", "0.5", "1\nRounded"])
ax.set_xlabel("Position along the body axis"); ax.set_ylabel("Transverse area / area at centroid")
ax.set_title("Transverse sections along the axis", fontsize=8); ax.spines[["top", "right"]].set_visible(False)
fig.legend(handles=[Line2D([], [], color=CEN, lw=0.8, ls="--", label="Plane through the centroid"),
                    Line2D([], [], color=EQV, lw=0.8, ls=":", label="Equal-volume plane")],
           loc="lower center", bbox_to_anchor=(0.2, 0.0), ncol=1, frameon=False, fontsize=7)
for lab, axx in zip("abc", fig.axes[:3]):
    fig.text(axx.get_position().x0 - (0.0 if lab == "a" else 0.06), 0.95, f"({lab})", fontweight="bold", va="top")
for ext in ("png", "pdf", "svg"):
    fig.savefig(f"FigS3_teardrop_section_area.{ext}", dpi=600 if ext == "png" else None, facecolor="white")
print("median u_c", np.median(uc), "u_h", np.median(uh))
