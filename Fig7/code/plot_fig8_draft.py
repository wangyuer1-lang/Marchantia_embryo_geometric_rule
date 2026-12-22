"""Fig. 8 DRAFT: a hand sketch (2026-10-28) for the summary figure, built from the Fig. 7 assets.
Three boxes, left to right:
  (a) maternal cavity -> zygote (asymmetric blunt teardrop, body axis)
  (b) 1st division (wide spread of planes) -> 2nd division (narrow spread); table: distance from centroid small / small,
      angle to minimum-area plane large / small; below, selection-probability curves: wide (high effective temperature T)
      for the 1st, narrow (low T) for the 2nd
  (c) 16-cell embryo with inner and outer cells -> mother cell with the wall through the centre (no inner cell) or the
      wall shifted inward (inner cell)
Egg profile, palette and cone icons as in plot_fig7_panel0.py / plot_fig7.py. The 16-cell 3D icon is a raster crop of
Fig7_preview.png (draft only; the PPT version would reuse the vector icon). Output: Fig8_draft.png / .svg.
"""
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle, FancyArrowPatch, FancyBboxPatch
from PIL import Image
import tetra_icon

D = Path(__file__).resolve().parent
OUT = Path(r"<local>/assembled_20261007")
mpl.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman"], "font.size": 8, "svg.fonttype": "none"})
INK, CELL, WALL, FAN = "#4B4349", "#EDEAE6", "#8C6EAA", "#6E5F66"
TOP_FILL, BOT_FILL, CAVITY, TISSUE, GREEN, BOX = "#B9A5C8", "#D0C9C5", "#DCE8D8", "#E4DED8", "#5E8F62", "#BCB5B1"
import os
BW = bool(os.environ.get("FIG8_BW"))                     # black-line version (2026-10-28): no colour fills
CHEV, WALL_FACE, SUF = "#D6CFC9", WALL, ""
if BW:
    INK = WALL = FAN = GREEN = BOX = CHEV = "#000000"
    CELL = TOP_FILL = BOT_FILL = TISSUE = WALL_FACE = "#FFFFFF"   # cavity stays green (2026-10-28)
    SUF = "_bw"
tetra_icon.EDGE = INK
MINC = "#CC79A7"                                         # minimum-area plane: Okabe-Ito pink, solid (2026-10-28)
W, H = 16.9, 6.3
fig = plt.figure(figsize=(W / 2.54, H / 2.54)); fig.patch.set_facecolor("white")
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.set_aspect("equal"); ax.axis("off")   # page cm, y down

K = 0.224
prof = lambda s, a_: a_ * np.sqrt(np.clip(1 - s * s, 0, None)) * (1 + K * s)


def egg(cx, cy, b_, a_, n=301):                          # round end up, page coords
    s = np.linspace(-1, 1, n)
    return np.r_[np.c_[cx + prof(s, a_), cy - b_ * s], np.c_[cx - prof(s[::-1], a_), cy - b_ * s[::-1]]]


def arrow(p0, p1, lw=0.8, ms=7):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=ms, lw=lw, color=INK, zorder=9))


def txt(x, y, s, **k):
    return ax.text(x, y, s, ha=k.pop("ha", "center"), va=k.pop("va", "center"), zorder=10, **k)


def chord(P, p, v):
    out = []
    for sg in (1, -1):
        best = np.inf
        for q0, q1 in zip(P, np.roll(P, -1, 0)):
            e = q1 - q0; M = np.array([[sg * v[0], -e[0]], [sg * v[1], -e[1]]])
            if abs(np.linalg.det(M)) < 1e-12:
                continue
            t_, w_ = np.linalg.solve(M, q0 - p)
            if t_ > 1e-9 and -1e-9 <= w_ <= 1 + 1e-9:
                best = min(best, t_)
        out.append(p + sg * best * v)
    return out


def fan(P, p, base_deg, sigma, step=8, wall_y=None):
    for d in np.arange(-48, 49, step):
        w_ = np.exp(-0.5 * (d / sigma) ** 2)
        if w_ < 0.04 or d == 0:
            continue
        th = np.deg2rad(base_deg + d); v = np.array([np.cos(th), -np.sin(th)])
        e0, e1 = chord(P, p, v)
        if wall_y is not None:                           # stay inside the half (2-cell)
            for e in (e0, e1):
                if (e[1] - wall_y) * (p[1] - wall_y) < 0:
                    e[:] = p + (wall_y - p[1]) / (e[1] - p[1]) * (e - p)
        ax.plot([e1[0], e0[0]], [e1[1], e0[1]], color=FAN, lw=0.7, alpha=0.12 + 0.75 * w_, zorder=3)
    th = np.deg2rad(base_deg); v = np.array([np.cos(th), -np.sin(th)]); e0, e1 = chord(P, p, v)
    if wall_y is not None:
        for e in (e0, e1):
            if (e[1] - wall_y) * (p[1] - wall_y) < 0:
                e[:] = p + (wall_y - p[1]) / (e[1] - p[1]) * (e - p)
    ax.plot([e1[0], e0[0]], [e1[1], e0[1]], color=MINC, lw=1.3, zorder=2.5)   # behind the fan and the outline
    ax.add_patch(Circle(p, 0.035, color=INK, zorder=6))


# boxes and panel letters
for (x0, x1), let, ttl in (((0.15, 4.45), "(a)", "Cavity-shaped zygote"), ((4.75, 10.15), "(b)", "Weak geometric constraint"),
                           ((10.45, 16.75), "(c)", "Inner and outer cells")):
    ax.add_patch(FancyBboxPatch((x0, 0.15), x1 - x0, H - 0.3, boxstyle="round,pad=0,rounding_size=0.15", fc="white", ec=BOX, lw=0.75, zorder=0))
    txt(x0 + 0.12, 0.42, let, ha="left", fontweight="bold"); txt((x0 + x1) / 2 + 0.25, 0.42, ttl, fontweight="bold", color=INK)
for xa in (4.6, 10.3):
    ax.add_patch(FancyArrowPatch((xa - 0.12, 2.3), (xa + 0.14, 2.3), arrowstyle="simple,head_length=0.6,head_width=0.9,tail_width=0.35",
                                 mutation_scale=10, color=CHEV, lw=0, zorder=1))

# (a) cavity -> zygote
XA, YA, SC = 1.25, 2.25, 0.95
def egg_sc(cy, b_, a_):
    return egg(XA, YA - SC * cy, SC * b_, SC * a_)
ax.add_patch(Polygon([[XA - 0.17, YA + SC * 1.0], [XA - 0.15, YA + SC * 1.75], [XA + 0.15, YA + SC * 1.75], [XA + 0.17, YA + SC * 1.0]],
                     closed=True, fc=TISSUE, ec=INK, lw=0.6, zorder=1))
ax.add_patch(Polygon(egg_sc(0.04, 1.08, 0.86), closed=True, fc=TISSUE, ec=INK, lw=0.6, zorder=2))
ax.add_patch(Polygon([[XA - 0.05, YA + SC * 0.9], [XA - 0.05, YA + SC * 1.75], [XA + 0.05, YA + SC * 1.75], [XA + 0.05, YA + SC * 0.9]],
                     closed=True, fc=CAVITY, ec="none", zorder=3))
ax.add_patch(Polygon(egg_sc(0.02, 0.99, 0.76), closed=True, fc=CAVITY, ec=INK, lw=0.5, zorder=3))
ax.add_patch(Polygon(egg_sc(0.05, 0.85, 0.639), closed=True, fc=CELL, ec=INK, lw=0.8, zorder=4))
txt(XA, 4.25, "Cavity")
arrow((XA + 1.0, YA), (XA + 1.45, YA))
XZ = 3.45
ax.add_patch(Polygon(egg(XZ, YA, 0.85 * SC, 0.639 * SC), closed=True, fc=CELL, ec=INK, lw=0.8, zorder=4))
arrow((XZ, YA + 0.62), (XZ, YA - 0.62), lw=0.9)                  # body axis, towards the round end
txt(XZ, 4.25, "Zygote"); txt(XZ, 4.6, "asymmetric", color=FAN)

# (b) 1st and 2nd divisions
B_, A_ = 0.9, 0.677
X1, X2, YB = 6.3, 8.85, 1.75
P1 = egg(X1, YB, B_, A_); yc1 = YB - 0.08 * B_ / 0.9
ax.add_patch(Polygon(P1, closed=True, fc=CELL, ec="none", zorder=2))
ax.add_patch(Polygon(P1, closed=True, fc="none", ec=INK, lw=0.8, zorder=5))
fan(P1, np.array([X1, yc1]), 0, 22)
arrow((X1 + 0.85, YB), (X2 - 0.85, YB))
P2 = egg(X2, YB, B_, A_); yw = YB - 0.08 * B_ / 0.9
up = P2[P2[:, 1] <= yw]; lo = P2[P2[:, 1] >= yw]
ax.add_patch(Polygon(P2, closed=True, fc=BOT_FILL, ec="none", zorder=1))
ax.add_patch(Polygon(np.r_[up, [[X2 - prof((YB - yw) / B_, A_), yw]]], closed=True, fc=TOP_FILL, ec="none", zorder=1))
ax.add_patch(Polygon(P2, closed=True, fc="none", ec=INK, lw=0.8, zorder=5))
xw = prof((YB - yw) / B_, A_); ax.plot([X2 - xw, X2 + xw], [yw, yw], color=INK, lw=0.8, zorder=5)
for hp in (up, lo):
    fan(P2, hp.mean(0), 90, 9, wall_y=yw)
txt(X1, 2.95, "1st division"); txt(X2, 2.95, "2nd division")
for y_, lab in ((3.4, "Distance"), (3.75, "Angle")):
    txt(4.95, y_, lab, ha="left", color=FAN)
for x_, vals in ((X1, ("small", "large")), (X2, ("small", "small"))):
    for y_, v_ in zip((3.4, 3.75), vals):
        txt(x_ + 0.25, y_, v_, fontweight="bold" if v_ == "large" else "normal")
YL = 5.55
for x_, sig, hgt in ((X1, 0.48, 0.75), (X2, 0.17, 1.25)):
    tt = np.linspace(-1.1, 1.1, 301); yy = YL - hgt * np.exp(-0.5 * (tt / sig) ** 2)
    if not BW:
        ax.fill_between(x_ + tt, YL, yy, color=WALL, alpha=0.25, lw=0, zorder=2)
    ax.plot(x_ + tt, yy, color=WALL, lw=1.1, zorder=3)
    ax.plot([x_ - 1.15, x_ + 1.15], [YL, YL], color=INK, lw=0.6, zorder=3)
    hw = 1.18 * sig
    ax.add_patch(FancyArrowPatch((x_ - hw, YL + 0.22), (x_ + hw, YL + 0.22), arrowstyle="<|-|>", mutation_scale=5, lw=0.6, color=INK, zorder=4))
    txt(x_ + hw + 0.12, YL + 0.22, "T", ha="left", style="italic")

# (c) 16-cell embryo -> wall through the centre / shifted inward
XC = 11.35
ic = Image.open(OUT / "Fig7_preview.png").crop((1020, 500, 1170, 720))
ICON = ax.imshow(np.asarray(ic), extent=(XC - 0.6, XC + 0.6, 2.35, 0.65), zorder=2, interpolation="bicubic")   # 16-cell icon box (page cm)
txt(XC, 2.55, "16-cell")
# mother cells range from shallow to deep (Fig. 7c, plot_fig7.py stage 2), same icons at 0.77 x
WRATIO = {0.7: 1.549, 1.2: 1.084, 1.8: 0.797}
TINTS = ("#FFFFFF",) * 3 if BW else ("#E7D7D2", "#F1DAE6", "#E1D7EA")
arrow((XC + 0.7, 1.5), (XC + 1.1, 1.5))
for xc, hgt, tint in zip((13.25, 14.4, 15.55), (0.7, 1.2, 1.8), TINTS):
    a = fig.add_axes([(xc - 0.5) / W, 1 - (0.95 + 1.385) / H, 1.0 / W, 1.385 / H])
    a.set_xlim(-0.65, 0.65); a.set_ylim(0, 1.8); a.set_aspect("equal"); a.axis("off")
    size = 1.0 / WRATIO[hgt]
    tetra_icon.draw_rotated(a, 0.0, 1.75 - size, size, rot_deg=15, bulge=0.35, height=hgt, body=tint, lw_out=0.75, lw_in=0.5)
txt(14.4, 0.78, "Mother cells")
ax.add_patch(FancyArrowPatch((12.8, 2.55), (16.1, 2.55), arrowstyle="-|>", mutation_scale=7, lw=0.8, color=INK, zorder=9))
txt(12.8, 2.75, "Shallow", ha="left", fontsize=7, color=FAN); txt(16.1, 2.75, "Deep", ha="right", fontsize=7, color=FAN)
for (yc, kind, lab) in ((3.75, "shallow", "At centre"), (5.2, "deep", "Shifted inward")):
    s_, k_ = 1.05, (1.3 if kind == "shallow" else 1.0)
    a = fig.add_axes([(11.5 - k_ * s_ / 2) / W, 1 - (yc + s_ / 2) / H, k_ * s_ / W, s_ / H])
    a.set_xlim(-k_, k_); a.set_ylim(-1.05, 0.95); a.set_aspect("equal"); a.axis("off")
    if kind == "shallow":
        c, _ = tetra_icon.draw_fig3_upper(a, 0.02, -0.98, 1.5, lw_scale=1.6, body=CELL, wall=WALL_FACE)
        a.add_patch(Circle(c, 0.075, color=INK, zorder=12))
    else:
        tetra_icon.draw(a, 0.02, -0.98, 1.5, body=CELL, wall=WALL_FACE, tip_fill=None, kind="section", s=0.62, show_c=True,
                        lw_out=0.75, lw_in=0.5, c_point=tetra_icon.F + (tetra_icon.A - tetra_icon.F) / 3)
    arrow((12.55, yc), (13.55, yc))
    txt(13.05, yc - 0.22, lab, fontsize=7, color=FAN)
    txt(15.0, yc, "outer only" if kind == "shallow" else "inner + outer")

fig.savefig(D / f"Fig8{SUF}_draft.png", dpi=300, facecolor="white")
fig.savefig(D / f"Fig8{SUF}_draft.svg")
# PPT source: no raster icon (the vector 16-cell icon is copied into the box centred at x = XC, y 0.65-2.35 cm)
import json
ICON.remove()
fig.canvas.draw(); rend = fig.canvas.get_renderer(); inv = fig.transFigure.inverted(); TP = []
for tx in fig.findobj(lambda o: isinstance(o, mpl.text.Text)):
    if not tx.get_visible() or not tx.get_text().strip():
        continue
    bx = inv.transform(tx.get_window_extent(rend))
    if bx[1, 0] < 0 or bx[0, 0] > 1:
        continue
    TP.append(dict(text=tx.get_text(), cx=float(bx[:, 0].mean() * W), cy=float((1 - bx[:, 1].mean()) * H)))
json.dump(TP, open(D / f"Fig8{SUF}_text_pos.json", "w", encoding="utf-8"), ensure_ascii=False, indent=0)
fig.patch.set_alpha(0)
fig.savefig(D / f"Fig8{SUF}_forPPT.svg", transparent=True)
print("saved")
