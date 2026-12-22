"""Fig. 8 v2 (2026-10-28): redrawn as ONE continuous figure, no boxes and no (a)/(b)/(c); the cavity
drawing copied from the current Fig. 7(a) (venter, cavity and neck canal in green, green dashed cavity axis, embryo axis,
labels "Cavity axis" / "Embryo axis", no pressing arrows); all flow arrows in one style.
Flow, left to right: cavity-shaped zygote -> 1st division (wide spread) -> 2nd division (narrow spread), with the
distance / angle table and the selection curves below -> 16-cell embryo -> mother cells from shallow to deep, with the two
wall positions below (through the centre: outer only; shifted inward: inner + outer).
Minimum-area plane: Okabe-Ito pink #CC79A7, solid, drawn behind the fan and the outline.
FIG8_BW=1: black-line version (cavity stays green). Output: Fig8{_bw}_v2_draft.png, Fig8{_bw}_forPPT.svg, Fig8{_bw}_text_pos.json.
Earlier boxed layout: plot_fig8_draft.py.
"""
from pathlib import Path
import os
import json
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle, FancyArrowPatch
from PIL import Image
import tetra_icon

D = Path(__file__).resolve().parent
mpl.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman"], "font.size": 8, "svg.fonttype": "none"})
INK, CELL, WALL, FAN = "#4B4349", "#EDEAE6", "#8C6EAA", "#6E5F66"
TOP_FILL, BOT_FILL, CAVITY, TISSUE, GREEN = "#B9A5C8", "#D0C9C5", "#DCE8D8", "#E4DED8", "#5E8F62"
MINC = "#CC79A7"
BW = bool(os.environ.get("FIG8_BW"))
WALL_FACE, SUF, TINTS = WALL, "", ("#E7D7D2", "#F1DAE6", "#E1D7EA")
if BW:
    INK = WALL = FAN = "#000000"
    CELL = TOP_FILL = BOT_FILL = TISSUE = WALL_FACE = "#FFFFFF"   # cavity and cavity axis stay green
    SUF, TINTS = "_bw", ("#FFFFFF",) * 3
tetra_icon.EDGE = INK
W, H = 16.9, 7.25
fig = plt.figure(figsize=(W / 2.54, H / 2.54)); fig.patch.set_facecolor("white")
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.set_aspect("equal"); ax.axis("off")   # page cm, y down

K = 0.224
prof = lambda s, a_: a_ * np.sqrt(np.clip(1 - s * s, 0, None)) * (1 + K * s)


def egg(cx, cy, b_, a_, n=301):                          # round end up, page coords
    s = np.linspace(-1, 1, n)
    return np.r_[np.c_[cx + prof(s, a_), cy - b_ * s], np.c_[cx - prof(s[::-1], a_), cy - b_ * s[::-1]]]


ASTYLE = os.environ.get("FIG8_ARROW", "A")
ARROWS = {                                               # arrow style options (2026-10-28: the heavy arrows look ugly)
    "A": dict(arrowstyle="-|>,head_length=0.55,head_width=0.22", mutation_scale=10, lw=0.6, color=INK),   # thin, slim head
    "B": dict(arrowstyle="->,head_length=0.45,head_width=0.25", mutation_scale=10, lw=0.6, color=INK),    # thin, open head
    "C": dict(arrowstyle="simple,head_length=0.6,head_width=0.9,tail_width=0.35", mutation_scale=10, lw=0, color="#C8C8C8"),  # grey block (Fig. 7)
    "D": dict(arrowstyle="-|>,head_length=0.55,head_width=0.22", mutation_scale=10, lw=0.6, color="#8A8A8A"),  # thin grey
}


def arrow(x0, x1, y, lw=None):                           # the one flow-arrow style of the figure
    k = dict(ARROWS[ASTYLE])
    ax.add_patch(FancyArrowPatch((x0, y), (x1, y), shrinkA=0, shrinkB=0, zorder=9, **k))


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


def cut(e, p, wall_y):
    if wall_y is not None and (e[1] - wall_y) * (p[1] - wall_y) < 0:
        e[:] = p + (wall_y - p[1]) / (e[1] - p[1]) * (e - p)


def fan(P, p, base_deg, sigma, step=8, wall_y=None):
    for d in np.arange(-48, 49, step):
        w_ = np.exp(-0.5 * (d / sigma) ** 2)
        if w_ < 0.04 or d == 0:
            continue
        th = np.deg2rad(base_deg + d); v = np.array([np.cos(th), -np.sin(th)])
        e0, e1 = chord(P, p, v); cut(e0, p, wall_y); cut(e1, p, wall_y)
        ax.plot([e1[0], e0[0]], [e1[1], e0[1]], color=FAN, lw=0.7, alpha=0.12 + 0.75 * w_, zorder=3)
    th = np.deg2rad(base_deg); v = np.array([np.cos(th), -np.sin(th)]); e0, e1 = chord(P, p, v); cut(e0, p, wall_y); cut(e1, p, wall_y)
    ax.plot([e1[0], e0[0]], [e1[1], e0[1]], color=MINC, lw=1.3, zorder=2.5)     # behind the fan and the outline
    ax.add_patch(Circle(p, 0.035, color=INK, zorder=6))


YM = 1.75                                                # flow line (page cm)
AL, AG = 0.55, 0.15                                      # every flow arrow: same length, same gap to its neighbours

# ---------------------------------------------------------------- cavity-shaped zygote (= Fig. 7a, plot_fig7_partA.py)
SC, XA, YA = 0.9, 1.05, 1.8
B, A = 0.85, 0.639


def egg_a(cy, b_, a_, n=361):
    s = np.linspace(-1, 1, n)
    return np.r_[np.c_[XA + SC * prof(s, a_), YA - SC * (cy + b_ * s)], np.c_[XA - SC * prof(s[::-1], a_), YA - SC * (cy + b_ * s[::-1])]]


ven, cav = egg_a(0.04, 1.08, 0.86), egg_a(0.02, 0.99, 0.76)
y_ven_bot = YA - SC * (0.04 - 1.08); y_cav_bot = YA - SC * (0.02 - 0.99)
NW, CW, YN = 0.2, 0.065, 3.75
ax.add_patch(Polygon([[XA - NW, y_ven_bot - 0.12], [XA - NW * 0.85, YN], [XA + NW * 0.85, YN], [XA + NW, y_ven_bot - 0.12]],
                     closed=True, fc=TISSUE, ec=INK, lw=0.6, zorder=0))
ax.add_patch(Polygon(ven, closed=True, fc=TISSUE, ec=INK, lw=0.6, zorder=1))
ax.add_patch(Polygon([[XA - CW, y_cav_bot - 0.05], [XA - CW, YN], [XA + CW, YN], [XA + CW, y_cav_bot - 0.05]],
                     closed=True, fc=CAVITY, ec="none", zorder=3))
for sg in (1, -1):
    ax.plot([XA + sg * CW, XA + sg * CW], [y_cav_bot - 0.01, YN], color=INK, lw=0.5, zorder=4)
ax.add_patch(Polygon(cav, closed=True, fc=CAVITY, ec=INK, lw=0.5, zorder=3))
ax.add_patch(Polygon([[XA - CW + 0.005, y_cav_bot - 0.06], [XA - CW + 0.005, y_cav_bot + 0.03],
                      [XA + CW - 0.005, y_cav_bot + 0.03], [XA + CW - 0.005, y_cav_bot - 0.06]], closed=True,
                     fc=CAVITY, ec="none", zorder=4))
ax.add_patch(Polygon(egg_a(0.05, B, A), closed=True, fc=CELL, ec=INK, lw=0.8, zorder=5))
ax.plot([XA, XA], [YA - SC * 1.12, YN], color=GREEN, lw=1.0, ls=(0, (3, 2)), zorder=6)          # cavity axis
tl = np.deg2rad(3); r_ = 0.95 * SC
ax.plot([XA - r_ * np.sin(tl), XA + r_ * np.sin(tl)], [YA - SC * 0.05 + r_ * np.cos(tl), YA - SC * 0.05 - r_ * np.cos(tl)],
        color=INK, lw=0.8, zorder=7)                                                              # embryo axis
LX = XA + 1.05
txt(LX + 0.05, 0.6, "Cavity axis", ha="left", color=GREEN)
txt(LX + 0.05, 2.75, "Embryo axis", ha="left")
for (x0, y0), y1 in (((XA + 0.01, YA - SC * 1.05), 0.6), ((XA - 0.02, YA + SC * 0.6), 2.75)):
    ax.plot([x0, LX], [y0, y1], color=INK, lw=0.4, zorder=9)

# ---------------------------------------------------------------- 1st and 2nd divisions
B_, A_ = 0.9, 0.677
HW = A_ * 1.22                                           # half-width of the egg at its widest
x = 3.75; arrow(x, x + AL, YM); X1 = x + AL + AG + HW
x = X1 + HW + AG; arrow(x, x + AL, YM); X2 = x + AL + AG + HW
P1 = egg(X1, YM, B_, A_); yc1 = YM - 0.08 * B_ / 0.9
ax.add_patch(Polygon(P1, closed=True, fc=CELL, ec="none", zorder=2))
ax.add_patch(Polygon(P1, closed=True, fc="none", ec=INK, lw=0.8, zorder=5))
fan(P1, np.array([X1, yc1]), 0, 22)
P2 = egg(X2, YM, B_, A_); yw = yc1
up = P2[P2[:, 1] <= yw]; lo = P2[P2[:, 1] >= yw]
ax.add_patch(Polygon(P2, closed=True, fc=BOT_FILL, ec="none", zorder=1))
ax.add_patch(Polygon(np.r_[up, [[X2 - prof((YM - yw) / B_, A_), yw]]], closed=True, fc=TOP_FILL, ec="none", zorder=1))
ax.add_patch(Polygon(P2, closed=True, fc="none", ec=INK, lw=0.8, zorder=5))
xw = prof((YM - yw) / B_, A_); ax.plot([X2 - xw, X2 + xw], [yw, yw], color=INK, lw=0.8, zorder=5)
for hp in (up, lo):
    fan(P2, hp.mean(0), 90, 9, wall_y=yw)
txt(X1, 2.95, "1st division"); txt(X2, 2.95, "2nd division")
for y_, lab in ((3.55, "Distance"), (3.9, "Angle")):
    txt(X1 - 1.25, y_, lab, ha="right", color=FAN)
for x_, vals in ((X1, ("small", "large")), (X2, ("small", "small"))):
    for y_, v_ in zip((3.55, 3.9), vals):
        txt(x_, y_, v_, fontweight="bold" if v_ == "large" else "normal")
YL = 6.05
for x_, sig, hgt in ((X1, 0.45, 0.7), (X2, 0.16, 1.15)):
    tt = np.linspace(-1.15, 1.15, 301); yy = YL - hgt * np.exp(-0.5 * (tt / sig) ** 2)
    if not BW:
        ax.fill_between(x_ + tt, YL, yy, color=WALL, alpha=0.25, lw=0, zorder=2)
    ax.plot(x_ + tt, yy, color=WALL, lw=1.1, zorder=3)
    ax.plot([x_ - 1.2, x_ + 1.2], [YL, YL], color=INK, lw=0.6, zorder=3)
    hw = 1.18 * sig
    ax.add_patch(FancyArrowPatch((x_ - hw, YL + 0.22), (x_ + hw, YL + 0.22), arrowstyle="<|-|>", mutation_scale=5, lw=0.6, color=INK, zorder=4))
    txt(x_ + hw + 0.12, YL + 0.22, "T", ha="left", style="italic")

# ---------------------------------------------------------------- 3D: 4-cell -> 8-cell -> 16-cell (vector icons of Fig. 7b)
ICONS, XI = [], {}
x = X2 + HW + AG
for n in ("4", "8", "16"):
    arrow(x, x + AL, YM); xc = x + AL + AG + 0.6; XI[n] = xc
    ic = Image.open(D / f"Fig8_bw_icon{n}_crop.png").convert("RGB")
    ICONS.append(ax.imshow(np.asarray(ic), extent=(xc - 0.61, xc + 0.61, YM + 0.82, YM - 0.82), zorder=2, interpolation="bicubic"))
    txt(xc, 2.85, f"{n}-cell")
    x = xc + 0.6 + AG
XC = XI["16"]

# ---------------------------------------------------------------- 16-cell mother cells, shallow to deep (below the 16-cell)
ax.add_patch(FancyArrowPatch((XC, 3.05), (XC, 3.05 + AL), shrinkA=0, shrinkB=0, zorder=9, **ARROWS[ASTYLE]))
XM = (XC - 3.4, XC - 1.7, XC)
WRATIO = {0.7: 1.549, 1.2: 1.084, 1.8: 0.797}
YT3 = 4.05
for xc, hgt, tint in zip(XM, (0.7, 1.2, 1.8), TINTS):
    a = fig.add_axes([(xc - 0.55) / W, 1 - (YT3 + 1.52) / H, 1.1 / W, 1.52 / H])
    a.set_xlim(-0.65, 0.65); a.set_ylim(0, 1.8); a.set_aspect("equal"); a.axis("off")
    size = 1.0 / WRATIO[hgt]
    tetra_icon.draw_rotated(a, 0.0, 1.75 - size, size, rot_deg=15, bulge=0.35, height=hgt, body=tint, lw_out=0.75, lw_in=0.5)
txt(XC, 3.85, "Mother cells")
arrow(XM[0] - 0.5, XM[2] + 0.5, 5.45)
txt(XM[0] - 0.5, 5.67, "Shallow", ha="left", color=FAN); txt(XM[2] + 0.5, 5.67, "Deep", ha="right", color=FAN)

# ---------------------------------------------------------------- wall position -> inner / outer cells, under the shallow / deep ends
YO = 6.6
for (x0, kind, lab, res) in ((XM[0], "shallow", "Wall at centre", "outer only"), (XM[2], "deep", "Wall shifted inward", "inner + outer")):
    s_, k_ = 1.05, (1.3 if kind == "shallow" else 1.0)
    a = fig.add_axes([(x0 - k_ * s_ / 2) / W, 1 - (YO + s_ / 2) / H, k_ * s_ / W, s_ / H])
    a.set_xlim(-k_, k_); a.set_ylim(-1.05, 0.95); a.set_aspect("equal"); a.axis("off")
    if kind == "shallow":
        c, _ = tetra_icon.draw_fig3_upper(a, 0.02, -0.98, 1.5, lw_scale=1.6, body=CELL, wall=WALL_FACE)
        a.add_patch(Circle(c, 0.075, color=INK, zorder=12))
    else:
        tetra_icon.draw(a, 0.02, -0.98, 1.5, body=CELL, wall=WALL_FACE, tip_fill=None, kind="section", s=0.55, show_c=True,   # wall and C a little higher (2026-10-28; was 0.62 and 1/3)
                        lw_out=0.75, lw_in=0.5, c_point=tetra_icon.F + (tetra_icon.A - tetra_icon.F) * 0.28)
    xt = x0 + k_ * s_ / 2 + AG
    txt(xt, YO - 0.2, lab, ha="left", fontsize=7, color=FAN)
    txt(xt, YO + 0.17, res, ha="left")

print("X1 %.2f X2 %.2f XI %s XM %s" % (X1, X2, XI, np.round(XM, 2)))
fig.savefig(D / f"Fig8{SUF}_v2_draft{os.environ.get('FIG8_ARROW', '')}.png", dpi=300, facecolor="white")
for im_ in ICONS:                                        # PPT: the vector 3D icons are pasted into these boxes
    im_.remove()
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
