import csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from teardrop_model import profile_fn, area_curve, centroid_z
plt.rcParams.update({"font.family": ["Times New Roman", "serif"], "font.size": 8, "svg.fonttype": "none", "pdf.fonttype": 42,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
th_deg = np.arange(0, 91, 1); th = np.deg2rad(th_deg)
curves = np.load("real_2cell_area_curves.npy"); q1, md, q3 = np.percentile(curves, [25, 50, 75], axis=0)
EMB, LONG = "#1b7837", "#b2182b"; CUT = {0: "#2166ac", 30: "#e08214", 90: "#7b3294"}
def shape(ax, aspect, color, cut=None, s=1.0):
    z, r = profile_fn(aspect, 0.17); zc = centroid_z(z, r); zz = s*(z - zc)
    ax.fill_betweenx(zz, -s*r, s*r, color="0.93", lw=0); ax.plot(s*r, zz, color=color, lw=0.8); ax.plot(-s*r, zz, color=color, lw=0.8)
    if cut is not None:
        t = np.deg2rad(cut); d = np.array([np.cos(t), np.sin(t)]); q = np.linspace(-3, 3, 4001)
        x = q*d[0]; y = q*d[1]; m = np.abs(x) <= s*np.interp(y/s + zc, z, r, left=0, right=0)
        ax.plot(x[m], y[m], color="k", lw=1.0, ls=(0, (2.5, 1.5))); ax.plot(0, 0, "o", ms=1.8, color="k")
    ax.set_aspect("equal"); ax.axis("off"); return s*max(abs(zz[0]), abs(zz[-1]))
fig = plt.figure(figsize=(169/25.4, 88/25.4))
AX_B, AX_T = 0.32, 0.93                                      # shared bottom/top of both panels
axb = fig.add_axes([0.08, AX_B, 0.38, AX_T - AX_B])
ASPS = [(1.2, "#2b8cbe"), (1.37, "#000000"), (1.7, "#e08214"), (2.2, "#b2182b")]
axb.fill_between(th_deg, q1, q3, color="0.82", lw=0); axb.plot(th_deg, md, color="0.5", lw=1.6)
ends = {}
for asp, col in ASPS:
    zz, rr = profile_fn(asp, 0.17); a_ = area_curve(zz, rr, th); a_ = a_/a_[0]; axb.plot(th_deg, a_, color=col, lw=0.9); ends[asp] = a_[-1]
_AP = list(csv.DictReader(open("actual_plane_area.csv")))
axb.scatter([float(r["actual_tilt_deg"]) for r in _AP], [float(r["area_over_transverse"]) for r in _AP], s=4, facecolor="white", edgecolor="0.25", lw=0.45, zorder=7)
axb.set_xlim(0, 90); axb.set_xticks([0, 30, 60, 90]); axb.set_ylim(0.95, 2.3); axb.set_yticks(np.arange(1.0, 2.21, 0.2))
axb.set_xlabel("Tilt of the plane from transverse (°)"); axb.set_ylabel("Section area / transverse area"); axb.spines[["top", "right"]].set_visible(False)
p = axb.get_position(); W = p.width; H = 0.11
for deg in (0, 30, 90):
    xc = p.x0 + W*deg/90; ia = fig.add_axes([xc - 0.035, p.y0 - 0.11 - H, 0.07, H]); shape(ia, 1.37, "k", cut=deg); ia.set_xlim(-1.25, 1.25); ia.set_ylim(-1.65, 1.65)
# outlines in one aligned column at the curve ends; nudged apart vertically where needed, with a short leader line
items = []
for asp, col in ASPS:
    yf = p.y0 + (ends[asp] - 0.95)/(2.3 - 0.95)*p.height; h = 0.04 + 0.03*asp; items.append([yf, h, asp, col, yf])
items.sort(key=lambda t: t[0])
for k in range(1, len(items)):                     # push up until boxes do not overlap
    lo = items[k-1][4] + items[k-1][1]/2 + 0.008
    if items[k][4] - items[k][1]/2 < lo: items[k][4] = lo + items[k][1]/2
XC = p.x1 + 0.03
for yf, h, asp, col, yc in items:
    ia = fig.add_axes([XC - 0.015, yc - h/2, 0.03, h]); shape(ia, asp, col); ia.set_xlim(-1.2, 1.2); ia.set_ylim(-asp - 0.45, asp + 0.45)
    fig.add_artist(plt.Line2D([p.x1 + 0.002, XC - 0.017], [yf, yc], color=col, lw=0.5, transform=fig.transFigure))
# real embryos: grey band, marked by an embryo outline at the band end
yf = p.y0 + (md[-1] - 0.95)/(2.3 - 0.95)*p.height
# (b) all planes through the centroid of a representative embryo
B = list(csv.DictReader(open("basins_full.csv"))); maps = np.load("landscape_full_maps.npy", allow_pickle=True).item()
single = [b for b in B if b["n_basins"] == "1"]; mm = np.median([float(b["max_over_min"]) for b in single])
rep = min(single, key=lambda b: abs(float(b["max_over_min"]) - mm))["embryo"]; A = maps[rep]
THg = np.arange(0, 91, 3); PHg = np.deg2rad(np.arange(0, 360, 3))
side = AX_T - AX_B; axc = fig.add_axes([0.62, AX_B + 0.03, side*88/169*0.9, side*0.9], projection="polar")
pc = axc.pcolormesh(np.r_[PHg, 2*np.pi], THg, np.c_[A, A[:, :1]], shading="gouraud", cmap="viridis_r", vmin=1, vmax=1.5)
i, j = np.unravel_index(A.argmin(), A.shape); axc.plot(PHg[j], THg[i], "w*", ms=6, mec="k", mew=0.4)
axc.set_ylim(0, 90); axc.set_yticks([30, 60, 90]); axc.set_yticklabels(["30°", "60°", "90°"], fontsize=6); axc.set_xticks([]); axc.grid(lw=0.3, color="w")
q = axc.get_position(); cax = fig.add_axes([q.x1 + 0.03, AX_B + 0.08, 0.012, side - 0.16])
cb = fig.colorbar(pc, cax=cax); cb.set_label("Area / minimum area", fontsize=7); cb.ax.tick_params(labelsize=6); cb.outline.set_linewidth(0.5)
# distributions under the map, same radial scale (centre 0, edge 90): minimum-area plane vs actual first division plane
tilts = np.array([float(b["global_min_tilt"]) for b in B])
act = np.array([float(r["angle_1st_vs_bodyaxis"]) for r in csv.DictReader(open("actual_first_division_tilt.csv"))])
xc0 = q.x0 + q.width/2; ad = fig.add_axes([xc0, q.y0 - 0.17, q.width/2, 0.13])
rng = np.random.default_rng(4)
ad.scatter(tilts + rng.uniform(-0.8, 0.8, len(tilts)), 1.5 + rng.uniform(-0.3, 0.3, len(tilts)), s=4, color="0.25", lw=0)
ad.scatter(act, 0.5 + rng.uniform(-0.3, 0.3, len(act)), s=4, facecolor="white", edgecolor="0.25", lw=0.45)
ad.text(-3, 1.5, "Minimum-area", ha="right", va="center", fontsize=7); ad.text(-3, 0.5, "Actual", ha="right", va="center", fontsize=7)
ad.set_xlim(0, 90); ad.set_ylim(0, 2); ad.set_xticks([0, 30, 60, 90]); ad.set_yticks([]); ad.spines[["top", "right", "left"]].set_visible(False)
ad.set_xlabel("Tilt of the plane from transverse (°)", fontsize=7.5); ad.tick_params(labelsize=7)
fig.text(0.01, 0.98, "(a)", fontweight="bold", va="top"); fig.text(q.x0 - 0.04, 0.98, "(b)", fontweight="bold", va="top")
for ext in ("png", "pdf", "svg"): fig.savefig(f"FigS3_teardrop_section_area.{ext}", dpi=600 if ext == "png" else None, facecolor="white", bbox_inches="tight", pad_inches=0.03)
print("rep", rep)
