import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from teardrop_model import profile_fn, centroid_z
plt.rcParams.update({"font.family": ["Times New Roman", "serif"], "font.size": 8, "svg.fonttype": "none", "pdf.fonttype": 42})
ASP, TAU = 1.37, 0.17
z, r = profile_fn(ASP, TAU); zc = centroid_z(z, r)
OK, NG = "#1a9850", "#d73027"; C1, C2 = "#c6dbef", "#fdd0a2"
panels = [  # (title, tilt deg, offset along normal from centroid (max radius = 1), satisfied, violated text)
    ("Equal volume + minimum area", 0, 0.023, ["Equal volume", "Minimum area"], "Through the centroid:\nmissed by 2.3% of the radius"),
    ("Through the centroid + minimum area", 0, 0.0, ["Through the centroid", "Minimum area"], "Equal volume:\nsplit 48.8 : 51.2"),
    ("Equal volume + through the centroid", 48.3, 0.0, ["Equal volume", "Through the centroid"], "Minimum area:\n×1.16 (longitudinal cut ×1.36)"),
]
fig, axes = plt.subplots(1, 3, figsize=(169/25.4, 72/25.4)); fig.subplots_adjust(left=0.01, right=0.99, top=0.88, bottom=0.02, wspace=0.05)
X, Z = np.meshgrid(np.linspace(-1.1, 1.1, 600), np.linspace(z[0]-0.05, z[-1]+0.05, 700))
inside = np.abs(X) <= np.interp(Z, z, r, left=0, right=0)
for ax, (title, deg, off, good, bad) in zip(axes, panels):
    t = np.deg2rad(deg); n = np.array([np.sin(t), np.cos(t)])          # normal in (x, z) side view
    side = (X*n[0] + (Z - zc)*n[1] - off) > 0
    img = np.where(inside, np.where(side, 1, 2), 0).astype(float); img[img == 0] = np.nan
    ax.contourf(X, Z, img, levels=[0.5, 1.5, 2.5], colors=[C2, C1])
    ax.plot(r, z, "k", lw=0.9); ax.plot(-r, z, "k", lw=0.9)
    # the cut line, clipped to the shape
    d = np.array([np.cos(t), -np.sin(t)]); p0 = np.array([0, zc]) + off*n
    s = np.linspace(-3, 3, 6001); xs = p0[0] + s*d[0]; zs = p0[1] + s*d[1]
    m = np.abs(xs) <= np.interp(zs, z, r, left=0, right=0)
    ax.plot(xs[m], zs[m], color="k", lw=1.3)
    if deg > 0:   # also the longitudinal alternative
        ax.plot([0, 0], [z[0], z[-1]], color="k", lw=0.8, ls=(0, (3, 2)))
    ax.plot(0, zc, "o", ms=3.5, color="k", zorder=5)
    ax.set_aspect("equal"); ax.axis("off"); ax.set_xlim(-1.6, 1.6); ax.set_ylim(z[0] - 1.25, z[-1] + 0.15)
    ax.set_title(title, fontsize=8, fontweight="bold")
    y = z[0] - 0.2
    for g in good:
        ax.text(-1.45, y, "\u2713 " + g, color=OK, va="top", ha="left", fontfamily=["DejaVu Sans"], fontsize=6.8); y -= 0.25
    ax.text(-1.45, y, "\u2717 " + bad, color=NG, va="top", ha="left", fontfamily=["DejaVu Sans"], fontsize=6.8)
fig.text(0.5, 0.005, "Ideal teardrop with the median shape of 2-cell embryos (aspect ratio 1.37, taper 0.17). Rounded end up; dot, centroid; colours, the two daughter volumes.",
         ha="center", va="bottom", fontsize=6.5, color="0.3")
for ext in ("png", "pdf", "svg"): fig.savefig(f"three_conditions_schematic.{ext}", dpi=600 if ext == "png" else None, facecolor="white")
print("ok")
