import csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Arc
from matplotlib.lines import Line2D
plt.rcParams.update({"font.family": ["Times New Roman", "serif"], "font.size": 8, "svg.fonttype": "none", "pdf.fonttype": 42})
EPI, HYP = "#E69F00", "#0072B2"
rows = [r for r in csv.DictReader(open("epi_hypo_second_plane_angles_by_sample.csv")) if r["angle_top_second_vs_bottom_second_deg"] not in ("", "nan")]
ang = np.array([float(r["angle_top_second_vs_bottom_second_deg"]) for r in rows]); stg = np.array([r["embryo_stage"] for r in rows])
BINS = ((0, 30), (30, 60), (60, 90))
def pct(v): return [100*np.sum((v >= lo) & ((v < hi) if hi < 90 else (v <= hi)))/len(v) for lo, hi in BINS]
fig = plt.figure(figsize=(84/25.4, 58/25.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_aspect("equal"); ax.axis("off"); ax.set_xlim(-0.55, 6.75); ax.set_ylim(-4.2, 1.9)
XC = [1.75 + 2.0*k for k in range(3)]
for cx, a in zip(XC, [0, 45, 90]):
    R = 0.8; ax.add_patch(Circle((cx, 0.2), R, fc="0.95", ec="k", lw=0.9)); ax.plot([cx - R, cx + R], [0.2, 0.2], color=EPI, lw=1.8)
    r = np.deg2rad(a); ax.plot([cx - R*np.cos(r), cx + R*np.cos(r)], [0.2 - R*np.sin(r), 0.2 + R*np.sin(r)], color=HYP, lw=1.8, ls=(0, (3, 1.5)))
    if a > 0: ax.add_patch(Arc((cx, 0.2), 0.75, 0.75, theta1=0, theta2=a, color="k", lw=0.6))
    ax.text(cx, -0.85, f"{a}°", ha="center", va="top")
ax.text(XC[1], 1.3, "Viewed along the long axis", ha="center", va="bottom")
# table: columns aligned under the circles
y0 = -1.55; dy = 0.5
ax.plot([-0.5, 6.7], [y0 + 0.25, y0 + 0.25], color="k", lw=0.6)
for cx, (lo, hi) in zip(XC, BINS): ax.text(cx, y0, f"{lo}–{hi}°", ha="center", va="center", fontweight="bold")
ax.plot([-0.5, 6.7], [y0 - 0.25, y0 - 0.25], color="k", lw=0.4)
for i, (lab, m) in enumerate((("4-cell", stg == "4cell"), ("8-cell", stg == "8cell"), ("All", np.ones(len(ang), bool)))):
    yy = y0 - dy*(i + 1); v = ang[m]
    ax.text(-0.45, yy, lab, ha="left", va="center", fontsize=7)
    for cx, p in zip(XC, pct(v)): ax.text(cx, yy, f"{p:.0f}%", ha="center", va="center", fontsize=7.5, fontweight="bold" if lab == "All" else "normal")
ax.plot([-0.5, 6.7], [y0 - dy*3 - 0.25, y0 - dy*3 - 0.25], color="k", lw=0.6)
ax.legend(handles=[Line2D([], [], color=EPI, lw=1.8, label="Epibasal 2nd-division plane"), Line2D([], [], color=HYP, lw=1.8, ls=(0, (3, 1.5)), label="Hypobasal 2nd-division plane")],
          loc="lower center", bbox_to_anchor=(0.5, -0.02), ncol=2, frameon=False, fontsize=7)
for ext in ("png", "pdf", "svg"): fig.savefig(f"FigS4b_schematic.{ext}", dpi=600 if ext == "png" else None, facecolor="white")
print([round(x, 1) for x in pct(ang)])
