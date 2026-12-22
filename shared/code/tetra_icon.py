"""Mother-cell icon in the style of Fig. 3e: triangular pyramid, tip down, domed top (embryo surface).

Geometry is taken from the Fig. 3e Marchantia icon (fig3e_icon_geom.json, read from Fig3_assembled_editable.pptx),
normalised so that the tip is at (0, 0) and the top face spans height 1. Projected vertices:
L, R = back-left / back-right top corners, F = front top vertex, A = tip; the dome is the arc above L-R.
draw(ax, x, y, size, ...) draws it into data coordinates of `ax` with the tip at (x, y) and height `size`.
"""
from pathlib import Path
import json
import numpy as np
from matplotlib.patches import Polygon, Circle, FancyArrowPatch

_G = json.load(open(Path(__file__).with_name("fig3e_icon_geom.json")))
_by = {s["name"].split("_")[0]: s for s in _G}
_L = np.array(_by["191"]["paths"][0][0][:2]); _A = np.array(_by["191"]["paths"][0][1][:2]); _R = np.array(_by["191"]["paths"][0][2][:2])
_F = np.array(_by["189"]["paths"][0][1][:2])
_DOME = np.array([q[:2] for q in _by["188"]["paths"][0]])
_H = _A[1] - min(_L[1], _R[1])                       # tip to top corners (slide cm, y down)


def _n(p):  # normalise: tip (0,0), y up, top corners at y ≈ 1
    p = np.atleast_2d(p)
    return np.c_[(p[:, 0] - _A[0]) / _H, (_A[1] - p[:, 1]) / _H]


L, R, F, A, DOME = _n(_L)[0], _n(_R)[0], _n(_F)[0], _n(_A)[0], _n(_DOME)
G_TOP = (L + R + F) / 3                               # centroid of the top face (projected)
C_THIRD = G_TOP + (A - G_TOP) / 3                     # C at 1/3 of the way from the top face to the tip
EDGE = "#262321"


def section(s):
    """Horizontal cross-section at fraction s from the top face (0) to the tip (1): points on L-A, F-A, R-A."""
    return L + s * (A - L), F + s * (A - F), R + s * (A - R)


def frac_of(point_y):
    return (G_TOP[1] - point_y) / (G_TOP[1] - A[1])


def draw(ax, x, y, size, body="#EEF0F3", wall="#A9B0B9", tip_fill=None, kind="flat", s=None, show_c=False,
         lw_out=0.42 * 1.6, lw_in=0.3 * 1.6, wave=0.0, c_point=None, z=1):
    T = lambda p: np.c_[x + np.atleast_2d(p)[:, 0] * size, y + np.atleast_2d(p)[:, 1] * size]
    # body: two front faces + dome region
    ax.add_patch(Polygon(T(np.vstack([L, F, A])), closed=True, facecolor=body, edgecolor="none", zorder=z))
    ax.add_patch(Polygon(T(np.vstack([F, R, A])), closed=True, facecolor=body, edgecolor="none", zorder=z))
    ax.add_patch(Polygon(T(np.vstack([DOME, F])), closed=True, facecolor=body, edgecolor="none", zorder=z))
    cpt = C_THIRD if c_point is None else c_point
    if kind in ("flat", "curved", "section"):
        pl, pf, pr = section(s)
        if tip_fill:
            ax.add_patch(Polygon(T(np.vstack([pl, pf, A])), closed=True, facecolor=tip_fill, edgecolor="none", zorder=z + 1))
            ax.add_patch(Polygon(T(np.vstack([pf, pr, A])), closed=True, facecolor=tip_fill, edgecolor="none", zorder=z + 1))
        if kind == "curved":
            def bend(p, q, n=40):
                t = np.linspace(0, 1, n)[:, None]; pts = p + t * (q - p)
                xr = (pts[:, 0] - pl[0]) / (pr[0] - pl[0])           # 0..1 across the cell
                return np.c_[pts[:, 0], pts[:, 1] + wave * np.sin(2 * np.pi * xr)]
            front = np.vstack([bend(pl, pf), bend(pf, pr)]); back = bend(pl, pr)
            ax.add_patch(Polygon(T(np.vstack([front, back[::-1]])), closed=True, facecolor=wall, edgecolor="none", zorder=z + 2))
            ax.plot(*T(front).T, color=EDGE, lw=lw_in, zorder=z + 3)
            ax.plot(*T(back).T, color=EDGE, lw=lw_in, ls=(0, (2, 1.5)), zorder=z + 3)
        else:
            ax.add_patch(Polygon(T(np.vstack([pl, pf, pr])), closed=True, facecolor=wall, edgecolor="none", zorder=z + 2))
            ax.plot(*T(np.vstack([pl, pf, pr])).T, color=EDGE, lw=lw_in, zorder=z + 3)
            ax.plot(*T(np.vstack([pl, pr])).T, color=EDGE, lw=lw_in, ls=(0, (2, 1.5)), zorder=z + 3)
    elif kind == "anticlinal":                         # plane through tip A, corner R and midpoint N of L-F: contains the centroid (L+R+F+A)/4
        N = (L + F) / 2
        ax.add_patch(Polygon(T(np.vstack([N, R, A])), closed=True, facecolor=wall, edgecolor="none", alpha=0.95, zorder=z + 2))
        ax.plot(*T(np.vstack([N, R])).T, color=EDGE, lw=lw_in, ls=(0, (2, 1.5)), zorder=z + 3)
        ax.plot(*T(np.vstack([N, A])).T, color=EDGE, lw=lw_in, zorder=z + 3)
    # edges as in Fig. 3e
    ax.plot(*T(DOME).T, color=EDGE, lw=lw_out, zorder=z + 4)
    ax.plot(*T(np.vstack([L, A, R])).T, color=EDGE, lw=lw_out, zorder=z + 4)
    ax.plot(*T(np.vstack([L, F, R])).T, color=EDGE, lw=lw_in, zorder=z + 4)
    ax.plot(*T(np.vstack([L, R])).T, color=EDGE, lw=lw_in, ls=(0, (2, 1.5)), zorder=z + 4)
    ax.plot(*T(np.vstack([F, A])).T, color=EDGE, lw=lw_in, zorder=z + 4)
    if show_c:
        ax.add_patch(Circle(T(cpt)[0], 0.045 * size, color="k", zorder=z + 6))
    return T


def width():
    return max(R[0], DOME[:, 0].max()) - min(L[0], DOME[:, 0].min())


def top():
    return DOME[:, 1].max()


def draw_fig3_upper(ax, x, y, size, lw_scale=1.6, z=1, body=None, wall=None):
    """The upper Marchantia icon of Fig. 3e (anticlinal curved wall), copied from Fig3_assembled_editable.pptx geometry
    (fig3e_icon_geom_upper.json; legend marker shapes 181/182 excluded). Tip at (x, y), height scaled like draw()."""
    G = json.load(open(Path(__file__).with_name("fig3e_icon_geom_upper.json")))
    by = {s["name"].split("_")[0]: s for s in G}
    l, a, r = (np.array(q[:2]) for q in by["201"]["paths"][0])
    f = np.array(by["202"]["paths"][0][0][:2])
    dome_top = min(q[1] for q in by["200"]["paths"][0])
    wu, hu = r[0] - l[0], a[1] - dome_top                 # the Fig. 3 icon is flatter than draw()'s icon
    wl, hl = R[0] - L[0], top()
    h = np.sqrt(wu * hu / (wl * hl))                      # equal sqrt(width x height) so the two icons look the same size
    n = lambda p: np.c_[x + (np.asarray(p)[:, 0] - a[0]) / h * size, y + (a[1] - np.asarray(p)[:, 1]) / h * size]
    for s in G:
        if s["name"].split("_")[0] in ("181", "182"):
            continue
        for p in s["paths"]:
            xy = n([q[:2] for q in p])
            if s["fill"] and not s["line"]:
                fc = "#" + s["fill"]
                if body and s["fill"].upper() == "F9E3CE": fc = body      # optional recolouring of the Fig. 3e icon
                if wall and s["fill"].upper() == "D9700E": fc = wall
                ax.add_patch(Polygon(xy, closed=True, facecolor=fc, edgecolor="none", zorder=z))
            elif s["line"]:
                ax.plot(*xy.T, color="#" + s["line"], lw=(s["lw"] or 0.3) * lw_scale, ls=(0, (2, 1.5)) if s["dash"] == "cust" else "-", zorder=z + 2)
    nn = lambda p: n(np.atleast_2d(p))[0]
    g_top = (l + r + f) / 3
    c = g_top + (a - g_top) / 3       # same C rule as draw(): 1/3 of the way from the top face to the tip
    return nn(c), nn(a)



def draw_rotated(ax, x, y, size, rot_deg=25, elev_deg=22, body="#F9E3CE", lw_out=0.8, lw_in=0.55, z=1, height=1.25, bulge=0.32):
    """Same pyramid-with-domed-top as the Fig. 3e icon, built in 3D so it can be turned about its vertical
    (inward) axis. Top = curved cap over the top triangle, z = H + bulge*27*b0*b1*b2 (barycentric).
    Outline = convex hull of the projected solid. Returns projected tip, top-face centre and corners."""
    from scipy.spatial import ConvexHull
    e = np.deg2rad(elev_deg); r0 = np.deg2rad(rot_deg)
    angs = r0 + np.deg2rad([-90, 30, 150])
    top3 = np.c_[np.cos(angs), np.sin(angs), np.full(3, height)]
    A3 = np.zeros(3)
    proj = lambda p: np.c_[np.atleast_2d(p)[:, 0], np.atleast_2d(p)[:, 2] * np.cos(e) + np.atleast_2d(p)[:, 1] * np.sin(e)]
    cam = np.array([0, -np.cos(e), np.sin(e)])
    g = np.linspace(0, 1, 31); B = np.array([(a, b, 1 - a - b) for a in g for b in g if a + b <= 1 + 1e-9])
    cap = B @ top3; rho = np.hypot(cap[:, 0], cap[:, 1]); cap[:, 2] = height + bulge * (1 - rho ** 2)  # spherical-like dome
    allp = proj(np.vstack([cap, A3]))
    P = proj(top3); A2 = proj(A3)[0]; C2 = proj(top3.mean(0))[0]
    hull = allp[ConvexHull(allp).vertices]
    s_ = size / (allp[:, 1].max() - A2[1])
    T = lambda q: np.c_[x + (np.atleast_2d(q)[:, 0] - A2[0]) * s_, y + (np.atleast_2d(q)[:, 1] - A2[1]) * s_]
    ax.add_patch(Polygon(T(hull), closed=True, facecolor=body, edgecolor=EDGE, lw=lw_out, zorder=z, joinstyle="round"))
    ctr = top3.mean(0) * 0.75
    vis = {}
    for i in range(3):
        j = (i + 1) % 3
        n = np.cross(top3[i] - A3, top3[j] - A3)
        if n @ ((top3[i] + top3[j] + A3) / 3 - ctr) < 0:
            n = -n
        vis[(i, j)] = n @ cam > 0
    hpath = np.vstack([hull, hull[:1]])

    def on_hull(a, b):
        m = (a + b) / 2
        d = min(np.linalg.norm(np.cross(q2 - q1, m - q1)) / max(np.linalg.norm(q2 - q1), 1e-9) for q1, q2 in zip(hpath[:-1], hpath[1:]))
        return d < 1e-3
    for i in range(3):
        if on_hull(A2, P[i]):
            continue
        faces = [k for k in vis if i in k]
        ls = "-" if any(vis[k] for k in faces) else (0, (2, 1.5))
        ax.plot(*T(np.vstack([A2, P[i]])).T, color=EDGE, lw=lw_in, ls=ls, zorder=z + 3)
    for (i, j), v in vis.items():
        ax.plot(*T(np.vstack([P[i], P[j]])).T, color=EDGE, lw=lw_in, ls="-" if v else (0, (2, 1.5)), zorder=z + 3)
    draw_rotated.last_vis = dict(vis)                    # side-face visibility, for drawing sections in the same perspective
    return T(A2)[0], T(C2)[0], T(P)
