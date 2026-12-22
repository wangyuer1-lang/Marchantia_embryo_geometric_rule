"""Grey mother-cell shape icons (no division wall) shared by Fig. 5e and the shape supplement (plot_figS_shape.py).

The Fig. 3e pyramid (tetra_icon.py: tip down, domed outer surface) scaled sx (width) and sy (inward length) about the
tip; dome multiplies the bulge of the outer surface above its base line. Icons are drawn into an axes with data box
-1..1, tip at the bottom. k is a common scale so icons in one figure stay comparable. 2026-11-04.
"""
import numpy as np
from matplotlib.patches import Polygon, FancyArrowPatch
import tetra_icon as ti

ICON_FILL, ICON_SHADE = "#EEF0F3", "#A9B0B9"          # grey icon colours of Fig. 5


def geom(sx=1.0, sy=1.0, dome=1.0, **_):
    base = lambda px: ti.L[1] + (px - ti.L[0]) * (ti.R[1] - ti.L[1]) / (ti.R[0] - ti.L[0])
    dm = ti.DOME.copy(); dm[:, 1] = base(dm[:, 0]) + dome * (dm[:, 1] - base(dm[:, 0]))
    S = lambda p: np.c_[np.atleast_2d(p)[:, 0] * sx, np.atleast_2d(p)[:, 1] * sy]
    return S, S(dm)


def extent(cfg):
    S, dm = geom(**cfg)
    P = np.vstack([S(np.vstack([ti.L, ti.R, ti.F, ti.A])), dm])
    return np.ptp(P[:, 0]), P[:, 1].max() - ti.A[1]


def common_scale(cfgs, box=1.9):
    return box / max(max(extent(c)) for c in cfgs)


K_FIG5 = 1.5                                          # scale of the Fig. 5 (b)-(d) icons (tetra_icon.draw size 1.5)
TIP_Y = -0.98                                         # their tip height in the -1.05..0.95 icon box
BOX = (-1.2, 1.2, -1.05, 1.45)                        # data box of an icon axes; 0.5 cm per unit like the Fig. 5 icons


def axes_box(axcm, xc, y_bottom, cm_per_unit=0.5):
    """Icon axes centred at page x xc whose data y = -1.05 sits at page y_bottom (cm, y down), same scale as Fig. 5."""
    x0, x1, y0, y1 = BOX
    w, h = (x1 - x0) * cm_per_unit, (y1 - y0) * cm_per_unit
    return axcm(xc - w / 2, y_bottom - h, w, h)


def draw(a, k=K_FIG5, sx=1.0, sy=1.0, dome=1.0, shade_top=False, depth_bar=False, tip_y=TIP_Y, box=BOX):
    a.set_xlim(*box[:2]); a.set_ylim(*box[2:]); a.set_aspect("equal"); a.axis("off")
    S, dm0 = geom(sx, sy, dome)
    T = lambda p: np.c_[S(p)[:, 0] * k, tip_y + S(p)[:, 1] * k]
    dm = np.c_[dm0[:, 0] * k, tip_y + dm0[:, 1] * k]
    L, R, F, A = ti.L, ti.R, ti.F, ti.A
    top = np.vstack([dm, T(F)])
    for poly in (T(np.vstack([L, F, A])), T(np.vstack([F, R, A])), top):
        a.add_patch(Polygon(poly, closed=True, facecolor=ICON_FILL, edgecolor="none", zorder=1))
    if shade_top:                                     # the outer surface is the measured quantity
        a.add_patch(Polygon(top, closed=True, facecolor=ICON_SHADE, edgecolor="none", zorder=2))
    lo, li = 0.75, 0.5
    a.plot(*dm.T, color=ti.EDGE, lw=lo, zorder=4)
    a.plot(*T(np.vstack([L, A, R])).T, color=ti.EDGE, lw=lo, zorder=4)
    a.plot(*T(np.vstack([L, F, R])).T, color=ti.EDGE, lw=li, zorder=4)
    a.plot(*T(np.vstack([L, R])).T, color=ti.EDGE, lw=li, ls=(0, (2, 1.5)), zorder=4)
    a.plot(*T(np.vstack([F, A])).T, color=ti.EDGE, lw=li, zorder=4)
    if depth_bar:                                     # inward length, from the outer surface to the tip
        g = T(ti.G_TOP)[0]; t = T(A)[0]
        a.add_patch(FancyArrowPatch(g, t + np.array([0, 0.04]), arrowstyle="<|-|>", mutation_scale=4, lw=0.5, color="#4D4D4D", zorder=6))
