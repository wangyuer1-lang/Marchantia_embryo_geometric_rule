"""Fig. 8 lineage of MOTHER-CELL shapes (2026-11-02; v2: single cells, not whole embryos). Each icon is the cell that
divides next, drawn in 3D at one common scale: zygote -> half (after the 1st division) -> quarter (after the 2nd)
-> octant (after the 3rd) = the 16-cell-stage mother cell; arrows converge on the 'Mother cells' block (shallow to deep).
Vertical dots = the continuum between the two drawn branches.
Branch values from the data (Fig. 4d; division_plane_data_long.csv), schematic representatives:
  1st division: wall deviation from the transverse minimum-area plane, 2-cell dtheta median 15.7, IQR 9.8-51.1 deg
     -> branches 0 and 50 deg
  2nd division: longitudinal wall through the half's centroid, 4-cell dtheta median 7-8, IQR up to 11.8 deg
     -> branches 0 and 12 deg
  3rd division: longitudinal wall through the quarter's centroid, perpendicular to the 2nd wall (no branching drawn)
Cells followed: the upper (hypobasal) daughter at the 1st division, then one daughter at each later division.
3D: egg of revolution r(z) = A sqrt(1-z^2)(1+0.224 z) (Fig. 2c profile, round end up), orthographic view from 20 deg
above; each cell = convex hull of sampled boundary points; sharp edges (faces meeting at > 15 deg) drawn, visible solid,
hidden dotted grey, as the 4-, 8-, 16-cell icons. Drawn on the Fig8_bw canvas (19.01 x 12.0 cm).
v1 (whole embryos) in backup_before_mu_fixes_20261021/plot_fig8_lineage_v1_embryos_20261102.py.
Output: Fig8_lineage_forPPT.svg, Fig8_lineage_overlay.png, Fig8_lineage_text_pos.json.
"""
from pathlib import Path
import json
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch, PathPatch
from matplotlib.path import Path as MPath
from scipy.spatial import ConvexHull

D = Path(__file__).resolve().parent
mpl.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman"], "font.size": 8, "svg.fonttype": "none"})
W, H = 19.01, 12.0
fig = plt.figure(figsize=(W / 2.54, H / 2.54)); fig.patch.set_alpha(0)
ax = fig.add_axes([0, 0, 1, 1]); ax.patch.set_alpha(0); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.set_aspect("equal"); ax.axis("off")
INK, HID = "#000000", "#8A8A8A"

K, A_ = 0.224, 0.75
r_ = lambda z: A_ * np.sqrt(np.clip(1 - z * z, 0, None)) * (1 + K * z)
E = np.deg2rad(20)
VIEW = np.array([0.0, -np.cos(E), np.sin(E)])
EX, EY = np.array([1.0, 0, 0]), np.array([0.0, np.sin(E), np.cos(E)])
SC = 0.66                                                # cm per unit (zygote 2 units tall -> 1.32 cm)

_z = np.linspace(-1, 1, 161); _p = np.linspace(0, 2 * np.pi, 320, endpoint=False)
ZZ, PP = np.meshgrid(_z, _p, indexing="ij")
SURF = np.c_[(r_(ZZ) * np.cos(PP)).ravel(), (r_(ZZ) * np.sin(PP)).ravel(), ZZ.ravel()]
_g = np.mgrid[-0.8:0.8:41j, -0.8:0.8:41j, -1:1:51j].reshape(3, -1).T
VOL = _g[(_g[:, 0] ** 2 + _g[:, 1] ** 2) <= r_(_g[:, 2]) ** 2]
ZC = np.trapezoid(np.pi * r_(_z) ** 2 * _z, _z) / np.trapezoid(np.pi * r_(_z) ** 2, _z)


def inside(P, cuts):
    m = np.ones(len(P), bool)
    for n, c, sg in cuts:
        m &= sg * ((P - c) @ n) >= -1e-9
    return m


def cell_points(cuts):
    pts = [SURF[inside(SURF, cuts)]]
    for i, (n, c, sg) in enumerate(cuts):                # planar faces
        u = np.cross(n, [0.31, 0.17, 0.93]); u /= np.linalg.norm(u); v = np.cross(n, u)
        a, b = np.meshgrid(np.linspace(-1.1, 1.1, 111), np.linspace(-1.1, 1.1, 111))
        Q = c + a.ravel()[:, None] * u + b.ravel()[:, None] * v
        Q = Q[(np.abs(Q[:, 2]) <= 1) & ((Q[:, 0] ** 2 + Q[:, 1] ** 2) <= r_(np.clip(Q[:, 2], -1, 1)) ** 2)]
        others = [cc for j, cc in enumerate(cuts) if j != i]
        pts.append(Q[inside(Q, others)])
    return np.vstack(pts)


def proj(P):
    return np.c_[P @ EX, -(P @ EY)]


def edge_paths(Q, segs, ink, zb, minh=0.4):
    """sharp edges as ONE path per visibility class (chained polylines), not one SVG path per hull segment"""
    for vis in (True, False):
        adj = {}
        for a, b, v in segs:
            if v == vis:
                adj.setdefault(a, []).append(b); adj.setdefault(b, []).append(a)
        verts, codes, seen = [], [], set()
        for start in sorted(adj, key=lambda k: len(adj[k]) != 1):
            for nb in adj[start]:
                if (start, nb) in seen:
                    continue
                chain = [start, nb]; seen |= {(start, nb), (nb, start)}
                while len(adj[chain[-1]]) == 2:
                    nxt = [c for c in adj[chain[-1]] if (chain[-1], c) not in seen]
                    if not nxt:
                        break
                    seen |= {(chain[-1], nxt[0]), (nxt[0], chain[-1])}; chain.append(nxt[0])
                clen = np.linalg.norm(np.diff(np.asarray([Q[i] for i in chain]), axis=0), axis=1).sum()
                if (not vis and clen < minh) or (len(adj[chain[0]]) == 1 and len(adj[chain[-1]]) == 1 and clen < 0.12):
                    continue      # hidden: only long, continuous back edges (as in the mother-cell icons); no scraps
                verts += [Q[i] for i in chain]; codes += [MPath.MOVETO] + [MPath.LINETO] * (len(chain) - 1)
        if verts:
            ax.add_patch(PathPatch(MPath(np.array(verts), codes), fc="none", ec=ink,   # hidden: black fine dots, as the
                                   lw=0.5, ls="-" if vis else (0, (0.7, 0.9)), capstyle="butt",  # mother-cell icons
                                   joinstyle="round", zorder=(4 if vis else 3) + zb))


def _F(P):                                                # egg implicit function (< 0 inside)
    P = np.atleast_2d(P); return P[:, 0] ** 2 + P[:, 1] ** 2 - r_(np.clip(P[:, 2], -1, 1)) ** 2 + np.where(np.abs(P[:, 2]) > 1, 9, 0)


def _egg_normal(P):
    h = 1e-5; dr = (r_(np.clip(P[:, 2] + h, -1, 1)) - r_(np.clip(P[:, 2] - h, -1, 1))) / (2 * h)
    g = np.c_[2 * P[:, 0], 2 * P[:, 1], -2 * r_(P[:, 2]) * dr]; return g / np.linalg.norm(g, axis=1, keepdims=True).clip(1e-12)


def _runs(mask):                                          # index runs where mask is True (open list)
    out, cur = [], []
    for i, m in enumerate(mask):
        if m:
            cur.append(i)
        elif cur:
            out.append(cur); cur = []
    if cur:
        out.append(cur)
    return out


def exact_edges(cuts):
    """2026-11-02: edges computed exactly, not guessed from the sample mesh. Rim of every wall on the cell
    surface and every wall-wall line, clipped by the other walls; returns [(points (k,3), visible bool), ...]"""
    out = []
    for i, (n, c, sg) in enumerate(cuts):
        n = np.asarray(n, float); others = [cc for j, cc in enumerate(cuts) if j != i]
        u = np.cross(n, [0.31, 0.17, 0.93]); u /= np.linalg.norm(u); v = np.cross(n, u)
        T = np.linspace(0, 2 * np.pi, 1441)[:-1]; D = np.cos(T)[:, None] * u + np.sin(T)[:, None] * v
        lo, hi = np.zeros(len(T)), np.full(len(T), 2.5)
        for _ in range(40):                               # wall-surface rim: ray from c in the wall plane to the egg
            m = (lo + hi) / 2; ins = _F(c + m[:, None] * D) < 0; lo = np.where(ins, m, lo); hi = np.where(ins, hi, m)
        R = c + lo[:, None] * D
        ok = inside(R, others) if others else np.ones(len(R), bool)
        vis = (np.asarray(-sg * n) @ VIEW > 0) | (_egg_normal(R) @ VIEW > 0)
        if ok.all():
            R = np.vstack([R, R[:1]]); vis = np.r_[vis, vis[:1]]; ok = np.ones(len(R), bool)
        else:
            k0 = np.argmin(ok); R = np.roll(R, -k0, 0); vis = np.roll(vis, -k0); ok = np.roll(ok, -k0)
        for run in _runs(ok):
            for flag, mask in ((True, vis[run]), (False, ~vis[run])):
                for sub in _runs(mask):
                    a0, a1 = max(sub[0] - 1, 0), min(sub[-1] + 1, len(run) - 1)   # overlap one sample: no gap
                    out.append((R[[run[q] for q in range(a0, a1 + 1)]], flag))
        for j in range(i + 1, len(cuts)):                 # wall-wall line
            n2, c2, sg2 = cuts[j]; n2 = np.asarray(n2, float)
            d = np.cross(n, n2)
            if np.linalg.norm(d) < 1e-6:
                continue
            d /= np.linalg.norm(d)
            A = np.vstack([n, n2, d]); b = np.array([n @ c, n2 @ c2, 0.0]); p0 = np.linalg.solve(A, b)
            t = np.linspace(-2.5, 2.5, 2001); L = p0 + t[:, None] * d
            oth = [cc for q, cc in enumerate(cuts) if q not in (i, j)]
            ok = (_F(L) < 0) & (inside(L, oth) if oth else True)
            visl = (np.asarray(-sg * n) @ VIEW > 0) or (np.asarray(-sg2 * n2) @ VIEW > 0)
            for run in _runs(ok):
                out.append((L[run], bool(visl)))
    return [(P, vflag) for P, vflag in out if len(P) >= 2]


def draw_cell(cuts, cx, cy, off3=None, anchor=None, hidden=True, sc=None, ink=INK, fill="white", olw=0.75, zb=0):
    """draw the cell; centred (projected bbox) at page (cx, cy), or, with anchor=(page point of 3D origin), placed
    rigidly. off3 = 3D shift (exploded view). Returns (half-height, half-width) in cm"""
    sc = SC if sc is None else sc
    P = cell_points(cuts); hull = ConvexHull(P)
    P2 = P + (0 if off3 is None else off3)
    Q = proj(P2) * sc
    if anchor is None:
        mid = (Q.min(0) + Q.max(0)) / 2; Q = Q + (np.array([cx, cy]) - mid)
    else:
        Q = Q + np.array(anchor)
    EDG = exact_edges(cuts)
    tr = lambda X: (proj(X + (0 if off3 is None else off3)) * sc) + (Q0shift)
    Q0shift = (np.array([cx, cy]) - (Q.min(0) + Q.max(0)) / 2 - (proj(P2) * sc).min(0) * 0) if False else 0
    # same page transform as Q
    Qraw = proj(P2) * sc; shift = Q[0] - Qraw[0]
    tr = lambda X: proj(X + (0 if off3 is None else off3)) * sc + shift
    allpts = np.vstack([Q] + [tr(X) for X, _ in EDG]) if EDG else Q
    sil = allpts[ConvexHull(allpts).vertices]
    if fill is not None:
        ax.add_patch(Polygon(sil, closed=True, fc=fill, ec="none", zorder=2 + zb))
    for vis in (True, False):
        if not vis and not hidden:
            continue
        verts, codes = [], []
        S0, S1 = sil, np.roll(sil, -1, 0); e = S1 - S0
        def near_out(Y):                                  # distance of each point to the outline
            t = np.clip(((Y[:, None, :] - S0) * e).sum(2) / (e * e).sum(1).clip(1e-12), 0, 1)
            return np.linalg.norm(S0 + t[..., None] * e - Y[:, None, :], axis=2).min(1)
        for X, vflag in EDG:
            if vflag == vis:
                Y = tr(X)
                if vis:
                    keep = np.ones(len(Y), bool)
                else:                                     # hidden part lying ON the outline (near + parallel): skip
                    mid = (Y[1:] + Y[:-1]) / 2; dv = Y[1:] - Y[:-1]
                    t = np.clip(((mid[:, None, :] - S0) * e).sum(2) / (e * e).sum(1).clip(1e-12), 0, 1)
                    dd = np.linalg.norm(S0 + t[..., None] * e - mid[:, None, :], axis=2); jn = dd.argmin(1)
                    cs = np.abs((dv * e[jn]).sum(1)) / (np.linalg.norm(dv, axis=1) * np.linalg.norm(e[jn], axis=1) + 1e-12)
                    on = (dd.min(1) < 0.03) & (cs > 0.9)
                    keep = np.r_[~on, True] & np.r_[True, ~on]
                for run in _runs(keep):
                    if len(run) >= 2:
                        verts += list(Y[run]); codes += [MPath.MOVETO] + [MPath.LINETO] * (len(run) - 1)
        if verts:
            ax.add_patch(PathPatch(MPath(np.array(verts), codes), fc="none", ec=ink, lw=0.5,
                                   ls="-" if vis else (0, (2, 1.5)), capstyle="butt", joinstyle="round",   # = tetra_icon dash (mother cells)
                                   zorder=(4 if vis else 3) + zb))
    ax.add_patch(Polygon(sil, closed=True, fc="none", ec=ink, lw=olw, zorder=5 + zb, joinstyle="round"))
    return (Q[:, 1].max() - Q[:, 1].min()) / 2, (Q[:, 0].max() - Q[:, 0].min()) / 2


def centroid(cuts):
    return VOL[inside(VOL, cuts)].mean(0)


def wall1(tilt):
    t = np.deg2rad(tilt); return (np.array([np.sin(t), 0.0, np.cos(t)]), np.array([0, 0, ZC]), 1)    # keep upper half


def wall_long(cuts, alpha, tilt=0.0, sign=1):
    """longitudinal wall through the cell's centroid, normal horizontal at angle alpha (deg) and tilted out of the
    horizontal by `tilt` (deg)"""
    c = centroid(cuts); a, t = np.deg2rad(alpha), np.deg2rad(tilt)
    n = np.array([np.cos(a) * np.cos(t), np.sin(a) * np.cos(t), np.sin(t)])
    return (n, c, sign)


def stealth(tip, u, L=0.21, Wd=0.1, notch=0.65):        # PowerPoint "stealth" head, as the arrows in the top row
    u = np.asarray(u, float) / np.linalg.norm(u); v = np.array([-u[1], u[0]]); tip = np.asarray(tip, float)
    ax.add_patch(Polygon([tip, tip - L * u + Wd * v, tip - notch * L * u, tip - L * u - Wd * v], closed=True,
                         fc=INK, ec="none", zorder=6.5))


def arrow(p0, p1, lw=0.75):
    p0, p1 = np.asarray(p0, float), np.asarray(p1, float); u = (p1 - p0) / np.linalg.norm(p1 - p0)
    ax.plot(*np.c_[p0, p1 - 0.5 * 0.21 * u], color=INK, lw=lw, zorder=6, solid_capstyle="butt"); stealth(p1, u)


def fork(x0, y0, x1, ys):
    xm = (x0 + x1) / 2
    ax.plot([x0, xm], [y0, y0], color=INK, lw=0.6, zorder=6)
    ax.plot([xm, xm], [min(ys), max(ys)], color=INK, lw=0.6, zorder=6)
    for y in ys:
        arrow((xm, y), (x1, y))


def vdots(x, y, gap):
    for k in (-1, 0, 1):
        ax.add_patch(plt.Circle((x, y + k * gap), 0.025, color=INK, zorder=6))


T = []
def txt(x, y, s, **k):
    T.append(ax.text(x, y, s, ha=k.pop("ha", "center"), va=k.pop("va", "center"), zorder=7, **k))


def draw_embryo(cells, cx, cy, gap=0.13, sc=0.5):
    """exploded embryo: every cell shifted outward from the embryo centroid by `gap` (units), drawn back to front with
    white fill so nearer cells hide farther ones; hidden edges omitted. Returns (half-height, half-width) in cm."""
    cen0 = np.array([0, 0, ZC]); items = []
    for cu in cells:
        c = centroid(cu); d = c - cen0; d = d / (np.linalg.norm(d) + 1e-9); items.append((c @ VIEW, cu, gap * d))
    allQ = []
    for cu in cells:
        allQ.append(proj(cell_points(cu)) * sc)
    Qa = np.vstack(allQ); ext = (Qa.max(0) - Qa.min(0)) / 2 + gap * sc
    anchor = np.array([cx, cy]) - (Qa.min(0) + Qa.max(0)) / 2
    for _, cu, o in sorted(items, key=lambda t: t[0]):
        draw_cell(cu, 0, 0, off3=o, anchor=anchor, hidden=False, sc=sc)
    return ext[1], ext[0]


def halves(t1):
    w = wall1(t1); return [[w], [(w[0], w[1], -1)]]


def split(cells, alphas):
    out = []
    for cu, a in zip(cells, alphas):
        w = wall_long(cu, a); out += [cu + [w], cu + [(w[0], w[1], -1)]]
    return out


def front_child(cu, w):
    """of the two daughters made by wall w, keep the one nearer the viewer (its outer surface faces the reader)"""
    a, b = cu + [w], cu + [(w[0], w[1], -1)]
    return a if centroid(a) @ VIEW > centroid(b) @ VIEW else b


def elbow(p0, p1):
    xm = (p0[0] + p1[0]) / 2
    ax.plot([p0[0], xm, xm], [p0[1], p0[1], p1[1]], color=INK, lw=0.6, zorder=6)
    arrow((xm, p1[1]), p1)


GHOST, HILITE = "#B5B5B5", "#D6D6D6"


def draw_tracked(cells, keep, cx, cy, sc=0.5, pull=0.55):
    """the whole embryo at this stage as a faint ghost (light-grey cell outlines, no fill); the tracked cell `keep` is
    drawn PULLED OUT of it (2026-11-02: 'separate it from the whole embryo'), shifted by `pull` units along its
    outward direction projected onto the picture plane, filled grey with a black outline. Returns (hh, hw, centre)."""
    cen0 = np.array([0, 0, ZC]); d = centroid(keep) - cen0; d = d - (d @ VIEW) * VIEW; d /= np.linalg.norm(d) + 1e-9
    off = pull * d
    Qa = proj(np.vstack([cell_points(cu) for cu in cells] + [cell_points(keep) + off])) * sc
    anchor = np.array([cx, cy]) - (Qa.min(0) + Qa.max(0)) / 2
    for cu in cells:
        draw_cell(cu, 0, 0, anchor=anchor, hidden=False, sc=sc, ink=GHOST, fill=None, olw=0.5)
    draw_cell(keep, 0, 0, off3=off, anchor=anchor, hidden=False, sc=sc, fill=HILITE, olw=0.8, zb=10)
    return (Qa[:, 1].max() - Qa[:, 1].min()) / 2, (Qa[:, 0].max() - Qa[:, 0].min()) / 2


def split_all(cells, alpha):
    out = []
    for cu in cells:
        w = wall_long(cu, alpha); out += [cu + [w], cu + [(w[0], w[1], -1)]]
    return out


# v4 (2026-11-02, "still hard to understand"): every lineage step shows the WHOLE embryo as a faint ghost with the
# tracked cell filled grey. Zygote -> 2-cell (1st wall 0 or 50 deg, continuum = dots) -> for each 2-cell two lineages:
# upper row follows the upper (hypobasal) cell, lower row the lower (epibasal) cell, through the 4-cell stage (after
# the 2nd division) and the 8-cell stage (after the 3rd division); the tracked 8-cell-stage cell is the mother cell of
# the 4th division, and the four lineages converge on the mother-cell block (shallow to deep).
# v8 (hand sketch 2026-11-02): zygote -> two lineages, the upper (round-end) cell and the lower (tapered-end) cell.
# Each lineage: a column of the 2-cell-stage cell (transverse 1st wall at the top <-> tilted 50 deg at the bottom, double
# arrow = continuum), bracket -> a column of its 8-cell-stage descendants (= mother cells of the 4th division) ordered
# flat / obtuse (top) <-> elongated / acute (bottom); the elongated ones form an inner cell at the 4th division (tip
# region shaded). Single cells only, one common scale.
CEN0 = np.array([0, 0, ZC])


def draw_single(cu, cx, cy, sc, inner=False):
    P = cell_points(cu); Q = proj(P) * sc; anchor = np.array([cx, cy]) - (Q.min(0) + Q.max(0)) / 2
    draw_cell(cu, 0, 0, anchor=anchor, sc=sc)
    if inner:                                            # 4th division shifted inward: tip piece = inner cell
        c = centroid(cu); u = CEN0 - c; u /= np.linalg.norm(u)
        tip = cu + [(u, c + 0.55 * (CEN0 - c), 1)]
        draw_cell(tip, 0, 0, anchor=anchor, hidden=False, sc=sc, fill=HILITE, olw=0.6, zb=10)
    return (Q[:, 1].max() - Q[:, 1].min()) / 2, (Q[:, 0].max() - Q[:, 0].min()) / 2


def darrow(x, y0, y1):                                    # continuum arrow, stealth heads at both ends
    L = 0.16; ax.plot([x, x], [y0 + 0.5 * L, y1 - 0.5 * L], color=INK, lw=0.75, zorder=6, solid_capstyle="butt")
    stealth((x, y0), (0, -1), L=L, Wd=0.075); stealth((x, y1), (0, 1), L=L, Wd=0.075)


def elong(cu):
    P = VOL[inside(VOL, cu)]; ev = np.linalg.eigvalsh(np.cov((P - P.mean(0)).T)); return np.sqrt(ev[-1] / ev[0])


def canon(cu):
    """rotation putting the cell in the mother-cell icon pose: inward direction (cell centroid -> embryo centroid) points
    down, the cell's widest horizontal direction along x"""
    c = centroid(cu); u = CEN0 - c; u /= np.linalg.norm(u)
    z = -u; P = VOL[inside(VOL, cu)] - c
    Pp = P - np.outer(P @ z, z); ev, evec = np.linalg.eigh(np.cov(Pp.T)); x = evec[:, -1]; x -= (x @ z) * z; x /= np.linalg.norm(x)
    y = np.cross(z, x); return np.vstack([x, y, z]), c


def depth_ratio(cu):
    R, c = canon(cu); P = (VOL[inside(VOL, cu)] - c) @ R.T
    return np.ptp(P[:, 2]) / np.ptp(P[:, 0])


def draw_pose(cu, cx, cy, sc, inner=False):
    """draw the cell in the canonical pose (tip down), centred at (cx, cy)"""
    R, c = canon(cu)
    def pts(cc):
        return (cell_points(cc) - c) @ R.T
    P = pts(cu); hull = ConvexHull(P); Q = proj(P) * sc; anchor = np.array([cx, cy]) - (Q.min(0) + Q.max(0)) / 2
    def render(P, hull, ink, fill, olw, zb, hidden):
        Q = proj(P) * sc + anchor; sil = Q[ConvexHull(Q).vertices]
        if fill:
            ax.add_patch(Polygon(sil, closed=True, fc=fill, ec="none", zorder=2 + zb))
        nrm = hull.equations[:, :3]; front = nrm @ VIEW > 0; edges = {}
        for fi, sp in enumerate(hull.simplices):
            for a, b in ((sp[0], sp[1]), (sp[1], sp[2]), (sp[2], sp[0])):
                edges.setdefault((min(a, b), max(a, b)), []).append(fi)
        segs = []
        for (a, b), fs in edges.items():
            if len(fs) != 2 or nrm[fs[0]] @ nrm[fs[1]] > np.cos(np.deg2rad(15)):
                continue
            vis = front[fs[0]] or front[fs[1]]
            if vis or hidden:
                segs.append((a, b, bool(vis)))
        edge_paths(Q, segs, ink, zb)
        ax.add_patch(Polygon(sil, closed=True, fc="none", ec=ink, lw=olw, zorder=5 + zb, joinstyle="round"))
    render(P, hull, INK, "white", 0.8, 0, True)
    if inner:                                            # 4th division shifted inward: the tip piece is the inner cell
        u = CEN0 - c; u /= np.linalg.norm(u)
        Pt = pts(cu + [(u, c + 0.5 * (CEN0 - c), 1)])
        render(Pt, ConvexHull(Pt), INK, HILITE, 0.6, 10, False)
    return (Q[:, 1].max() - Q[:, 1].min()) / 2, (Q[:, 0].max() - Q[:, 0].min()) / 2


# v11 (2026-11-02, rule confirmed): "remove the division planes, look at the daughter-cell shapes". 1st wall
# transverse; for the upper (hypobasal) and the lower (epibasal) cell the 2nd division is either PERPENDICULAR to the 1st
# wall (two alike daughters) or OBLIQUE to it (one acute-angled, one obtuse-angled daughter; angle to the preceding plane
# 57 deg, within the oblique group of Fig. 3c, 50-65 deg); every 2nd wall passes through the cell's centroid (Fig. 4c:
# small distance). Each daughter then divides perpendicular to both earlier walls (3rd division, Fig. 3d main cluster
# 85-90 deg), and its daughter is a 4th-division mother cell, drawn tip-down as in the mother-cell block.
GAP_PAIR = 0.1                                           # cm, gap between the two daughters of every pair
from matplotlib.path import Path as Path_


def draw_pair(cells, n, cx, cy, sc, gap=0.16, turn=None):
    """the two daughters of one division, side by side and slightly pulled apart along the wall normal n so they
    visibly fit back together (exploded view); returns half-height, half-width and each piece's page centre"""
    n = np.asarray(n, float); n = n / np.linalg.norm(n)
    # turn about the egg axis (the egg is a solid of revolution) so the wall normal lies `turn` deg from the screen
    # x axis: both pieces stay visible and pull apart sideways (3rd-division walls otherwise face the viewer)
    a = 0.0 if turn is None else np.deg2rad(turn) - np.arctan2(n[1], n[0])
    R = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
    cells = [[(R @ m, R @ c, sg) for m, c, sg in cu] for cu in cells]; n = R @ n
    # 2026-11-02 ("gaps are not the same"): pieces stay fitted in 3D and are pulled apart sideways ON THE PAGE
    # until the closest distance between their outlines is exactly GAP_PAIR
    Q0 = [proj(cell_points(cu)) * sc for cu in cells]
    sil = [q[ConvexHull(q).vertices] for q in Q0]
    side = [np.sign(q[:, 0].mean() - np.vstack(Q0)[:, 0].mean()) or (1.0 if i else -1.0) for i, q in enumerate(Q0)]

    def dist(sh):
        A = sil[0] + [side[0] * sh / 2, 0]; B = sil[1] + [side[1] * sh / 2, 0]
        def pd(P, R):
            S0, S1 = R, np.roll(R, -1, 0); e = S1 - S0
            t = np.clip(((P[:, None, :] - S0) * e).sum(2) / (e * e).sum(1).clip(1e-12), 0, 1)
            return np.linalg.norm(S0 + t[..., None] * e - P[:, None, :], axis=2).min()
        inside = Path_(B).contains_points(A).any() or Path_(A).contains_points(B).any()
        return -1.0 if inside else min(pd(A, B), pd(B, A))
    lo, hi = 0.0, 2.0
    for _ in range(40):
        m_ = (lo + hi) / 2
        lo, hi = (m_, hi) if dist(m_) < GAP_PAIR else (lo, m_)
    shifts = [np.array([side[i] * hi / 2, 0.0]) for i in range(2)]
    Qs = [Q0[i] + shifts[i] for i in range(2)]
    allq = np.vstack(Qs); anchor = np.array([cx, cy]) - (allq.min(0) + allq.max(0)) / 2
    order = sorted(range(2), key=lambda i: centroid(cells[i]) @ VIEW)
    for i in order:
        draw_cell(cells[i], 0, 0, anchor=anchor + shifts[i], sc=sc)
    cen = [anchor + (q.min(0) + q.max(0)) / 2 for q in Qs]
    return (allq[:, 1].max() - allq[:, 1].min()) / 2, (allq[:, 0].max() - allq[:, 0].min()) / 2, cen


def daughters2(half, oblique):
    t = 33.0 if oblique else 0.0                         # wall tilt from perpendicular to the 1st wall: 90 - 57 deg
    w = wall_long(half, 0, tilt=t); return [half + [w], half + [(w[0], w[1], -1)]], w


def daughters3(q, w1n, w2n, oblique):                   # 3rd division, perpendicular to both earlier walls or oblique to
    n3 = np.cross(w1n, w2n); n3 /= np.linalg.norm(n3)     # the preceding (2nd) wall: rotated by 33 deg about the 1st-wall
    if oblique:                                           # 2026-11-02 ("does not look oblique"): tilt it out of the
        t = np.deg2rad(33)                                # vertical instead, i.e. 57 deg to the 1st wall about the 2nd-wall
        ax_ = np.asarray(w2n, float) / np.linalg.norm(w2n)   # normal, like the oblique 2nd division
        n3 = n3 * np.cos(t) + np.cross(ax_, n3) * np.sin(t)
    c = centroid(q); return [q + [(n3, c, 1)], q + [(n3, c, -1)]]


def branch3(xs, ys, x_end, lab):                          # perpendicular / oblique fork, as at the 2nd division
    xm = xs + 0.15; xo = xm + 1.0
    ax.plot([xs, xm], [ys[0], ys[0]], color=INK, lw=0.6, zorder=6)
    ax.plot([xm, xm], [ys[0], (ys[1] + ys[2]) / 2], color=INK, lw=0.6, zorder=6)
    ax.plot([xm, xo], [(ys[1] + ys[2]) / 2] * 2, color=INK, lw=0.6, zorder=6)
    ax.plot([xo, xo], [ys[1], ys[2]], color=INK, lw=0.6, zorder=6)
    arrow((xm, ys[0]), (x_end, ys[0])); arrow((xo, ys[1]), (x_end, ys[1])); arrow((xo, ys[2]), (x_end, ys[2]))
    if lab:
        txt(xm + 0.08, ys[0] - 0.1, "perpendicular", ha="left", fontsize=8)
        txt(xm + 0.08, (ys[1] + ys[2]) / 2 + 0.05, "oblique", ha="left", va="top", fontsize=8)


import os
TURN3 = float(os.environ.get('TURN3', '-35'))
# 2026-11-02: every stage laid out with the SAME segment lengths: bracket -> shape arrow ARR (room for its label),
# shape -> right bracket GB, right bracket -> next bracket LINK; nominal half-widths per column
ARR, GB, LINK = 1.6, 0.1, 0.25
WZ, W1, W2, W3 = 0.38 + 0.06, 0.42, 0.68, 0.6
X0 = 0.55; xf = X0 + WZ + LINK; xl = xf + LINK
X1 = xl + ARR + W1; xb1 = X1 + W1 + GB; xm2 = xb1 + LINK
X2 = xm2 + ARR + W2; xb2 = X2 + W2 + GB; xm3 = xb2 + LINK
X3 = xm3 + ARR + W3
ROWS = {0: (3.75, 5.0, 6.25), 1: (6.65, 7.9, 9.15)}   # tighter gap between the two lineages
L1 = lambda ys: ax.plot([ys[0][0], ys[1][0]], [ys[0][1], ys[1][1]], color=INK, lw=0.6, zorder=6)


def stage(xm, X, W, y_top, y_bot, lab_top, lab_bot):    # left bracket at xm with labelled arrows to the two ends
    L1([(xm, y_top), (xm, y_bot)])
    for y, lab in ((y_top, lab_top), (y_bot, lab_bot)):
        arrow((xm, y), (X - W - 0.08, y)); txt((xm + X - W - 0.08) / 2, y - 0.06, lab, ha="center", va="bottom", fontsize=8)


def rtop(xb, y_top, y_mid):                               # only the untilted (top) case continues: half bracket from it
    L1([(xb - 0.08, y_top), (xb, y_top)]); L1([(xb, y_top), (xb, y_mid)])


def rbracket(xb, y_top, y_bot):
    L1([(xb, y_top), (xb, y_bot)]); L1([(xb - 0.08, y_top), (xb, y_top)]); L1([(xb - 0.08, y_bot), (xb, y_bot)])


def fate_labels(cells, cen, y, h):
    return                                                # flat / slender labels were removed in the PPT (2026-11-02)
    li = int(cen[1][0] < cen[0][0])
    for i, cu in enumerate(cells):
        out = -1 if i == li else 1
        txt(cen[i][0] + out * 0.12, y + h + 0.08, "slender" if elong(cu) >= max(elong(d) for d in cells) else "flat",
            ha="right" if out < 0 else "left", va="top", fontsize=8)


mids = []
n1 = np.array([0, 0, 1.0])
for k in (0, 1):
    yP, yA, yO = ROWS[k]; yh = (yP + yO) / 2; mids.append(yh)
    yt, yq = yh - 0.6, yh + 0.68                         # the same two rows in every column
    # 1st division: transverse <-> oblique (50 deg; 2-cell dtheta upper quartile 51)
    half = halves(0)[k]
    hh, _ = draw_single(half, X1, yt, 0.5); hq, _ = draw_single(halves(50)[k], X1, yq, 0.5)
    darrow(X1, yt + hh + 0.07, yq - hq - 0.07)
    # 2026-11-02: no "Upper cell" / "Lower cell" labels
    stage(xl, X1, W1, yt, yq, "non-oblique", "oblique"); rtop(xb1, yt, (yt + yq) / 2)
    # 2nd division of the transverse half: perpendicular (two alike quarters) <-> oblique (57 deg; flat + slender)
    dP, wP = daughters2(half, False); dO, wO = daughters2(half, True)
    hp, _, _ = draw_pair(dP, wP[0], X2, yt, 0.5); ho, _, cO = draw_pair(dO, wO[0], X2, yq, 0.5, gap=0.42)
    darrow(X2, yt + hp + 0.07, yq - ho - 0.07); fate_labels(dO, cO, yq, ho)
    L1([(xb1, (yt + yq) / 2), (xm2, (yt + yq) / 2)])
    stage(xm2, X2, W2, yt, yq, "non-oblique", "oblique"); rtop(xb2, yt, (yt + yq) / 2)
    # 3rd division of the perpendicular quarter: perpendicular to both walls <-> oblique (57 deg to the 1st wall)
    qP0 = max(dP, key=lambda cu: centroid(cu) @ VIEW)
    a3, b3 = daughters3(qP0, n1, wP[0], False), daughters3(qP0, n1, wP[0], True)
    h1, _, _ = draw_pair(a3, a3[0][-1][0], X3, yt, 0.5, gap=0.3, turn=TURN3)
    h2, _, c3 = draw_pair(b3, b3[0][-1][0], X3, yq, 0.5, gap=0.42, turn=TURN3)
    darrow(X3, yt + h1 + 0.07, yq - h2 - 0.07); fate_labels(b3, c3, yq, h2)
    L1([(xb2, (yt + yq) / 2), (xm3, (yt + yq) / 2)])
    stage(xm3, X3, W3, yt, yq, "non-oblique", "oblique")
YM = sum(mids) / 2
hz, wz = draw_cell([], X0, YM, sc=0.5); txt(X0, YM + hz + 0.2, "Zygote")
L1([(X0 + wz + 0.06, YM), (xf, YM)]); L1([(xf, mids[0]), (xf, mids[1])])
for ym in mids:
    L1([(xf, ym), (xl, ym)])
# step 4 (2026-11-02): the 3rd-division daughters are the 4th-division mother cells -> join both lineages and
# point into the mother-cell block (Shallow <-> Deep), which is moved right by BLK_SHIFT in the PPT
XBLK = 11.69; YBLK = 7.2                              # mother-cell block as placed in the figure
xb3 = X3 + W3 + GB; xc = xb3 + 0.62
for ym, (yt_, yq_) in zip(mids, [(m - 0.6, m + 0.68) for m in mids]):
    rbracket(xb3, yt_, yq_); L1([(xb3, (yt_ + yq_) / 2), (xc, (yt_ + yq_) / 2)])
L1([(xc, mids[0] + 0.04), (xc, mids[1] + 0.04)])
arrow((xc, YBLK), (XBLK - 0.08, YBLK))
print("X", [round(v, 2) for v in (X0, X1, X2, X3)], "right edge", round(X3 + W3, 2), "zygote half-width", round(wz, 2))

fig.savefig(D / "Fig8_lineage_overlay.png", dpi=1916 / W * 2.54, transparent=True)
fig.canvas.draw(); rend = fig.canvas.get_renderer(); inv = fig.transFigure.inverted(); TP = []
for t in T:
    b = inv.transform(t.get_window_extent(rend)); TP.append(dict(text=t.get_text(), cx=float(b[:, 0].mean() * W), cy=float((1 - b[:, 1].mean()) * H)))
json.dump(TP, open(D / "Fig8_lineage_text_pos.json", "w", encoding="utf-8"), ensure_ascii=False, indent=0)
fig.savefig(D / "Fig8_lineage_forPPT.svg", transparent=True)
print("ZC", round(ZC, 3), "saved")
