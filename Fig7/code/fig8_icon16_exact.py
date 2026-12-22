"""Fig. 8 top-row 16-cell icon redrawn from exact geometry (2026-11-02: perspective was wrong; structure unchanged).
Egg r(z)=0.75 sqrt(1-z^2)(1+0.224 z), view elevation 20 deg (as plot_fig8_lineage.py). 1st wall transverse at the
centroid height; lower tier: two perpendicular longitudinal walls, one edge-on (straight centre line); upper tier: two
walls at +-45 deg; inner core = egg scaled 0.6 about the centre of the 1st wall (upper dome, lower cup).
Convention of the 3rd-division icon: edges on the front surface solid, back ones thin grey dashes; interior wall-wall
lines (axis, equatorial radii) grey dashes; inner dome outline solid, inner cup: right half solid, left half dashed."""
from pathlib import Path
import numpy as np, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
D = Path(__file__).resolve().parent
K, A_ = 0.224, 0.75
r_ = lambda z: A_ * np.sqrt(np.clip(1 - z * z, 0, None)) * (1 + K * z)
E = np.deg2rad(20); VIEW = np.array([0.0, -np.cos(E), np.sin(E)])
EX, EY = np.array([1.0, 0, 0]), np.array([0.0, np.sin(E), np.cos(E)])
proj = lambda P: np.c_[P @ EX, P @ EY]
_z = np.linspace(-1, 1, 4001)
ZC = np.trapezoid(np.pi * r_(_z) ** 2 * _z, _z) / np.trapezoid(np.pi * r_(_z) ** 2, _z)
C = np.array([0, 0, ZC]); S = 0.6
INK, HID = "#000000", "#8A8A8A"
W_CM, H_CM = 1.25, 1.65
fig = plt.figure(figsize=(W_CM / 2.54, H_CM / 2.54)); fig.patch.set_alpha(0)
ax = fig.add_axes([0, 0, 1, 1]); ax.axis("off"); ax.set_aspect("equal")
ax.set_xlim(-0.82, 0.82); ax.set_ylim(-1.08, 1.08)

def nrm_out(P):                                  # outward normal of the outer egg
    h = 1e-5; dr = (r_(np.clip(P[:, 2] + h, -1, 1)) - r_(np.clip(P[:, 2] - h, -1, 1))) / (2 * h)
    g = np.c_[P[:, 0], P[:, 1], -r_(P[:, 2]) * dr]; return g / np.linalg.norm(g, axis=1, keepdims=True).clip(1e-12)

def draw(P, mask_solid, lw_s=0.5):
    Q = proj(P)
    def runs(m):
        out, cur = [], []
        for i, v in enumerate(m):
            if v: cur.append(i)
            elif cur: out.append(cur); cur = []
        if cur: out.append(cur)
        return out
    for rr in runs(mask_solid):
        rr = list(range(max(rr[0] - 1, 0), min(rr[-1] + 2, len(Q))))
        ax.plot(*Q[rr].T, color=INK, lw=lw_s, solid_capstyle="round", zorder=4)
    for rr in runs(~mask_solid):
        ax.plot(*Q[rr].T, color=HID, lw=0.35, ls=(0, (2.2, 1.6)), zorder=3)

def meridian(az, z0, z1, scale=1.0, n=400):      # curve of the wall plane at azimuth az on the (scaled) egg
    z = np.linspace(z0, z1, n); u = np.array([np.cos(az), np.sin(az), 0])
    P = []
    for sgn in (1, -1):
        zz = C[2] + (z - C[2]) * 1.0
        P.append(np.c_[sgn * r_(z)[:, None] * u[None, :2], z][:, [0, 1, 2]])
    return P

def wall_curves(az, zlo, zhi):                   # outer-surface meridian on both sides of the axis
    z = np.linspace(zlo, zhi, 500); out = []
    for sgn in (1, -1):
        P = np.c_[sgn * r_(z) * np.cos(az), sgn * r_(z) * np.sin(az), z]; out.append(P)
    return out

def inner_pts(P):                                 # map outer-surface points to the inner core surface
    return C + S * (P - C)

# outer silhouette
th = np.linspace(0, 2 * np.pi, 721); zz = np.linspace(-1, 1, 801)
pts = np.vstack([np.c_[r_(z) * np.cos(th), r_(z) * np.sin(th), np.full_like(th, z)] for z in zz[::4]])
Q = proj(pts)
from scipy.spatial import ConvexHull
h = Q[ConvexHull(Q).vertices]; ax.add_patch(plt.Polygon(h, closed=True, fc="white", ec="none", zorder=1)); ax.add_patch(plt.Polygon(h, closed=True, fc="none", ec=INK, lw=0.75, zorder=6))
# equator (1st wall rim)
eq = np.c_[r_(ZC) * np.cos(th), r_(ZC) * np.sin(th), np.full_like(th, ZC)]
draw(eq, nrm_out(eq) @ VIEW > 0)
# lower tier walls (az 0 edge-on: plane x = 0 contains VIEW? -> use az 90 deg for the edge-on wall) and upper tier at +-45
lower_az = [np.pi / 2, 0.0]; upper_az = [np.pi / 4, -np.pi / 4]
for az, (zlo, zhi) in [(a, (-1, ZC)) for a in lower_az] + [(a, (ZC, 1)) for a in upper_az]:
    for P in wall_curves(az, zlo, zhi):
        vis = nrm_out(P) @ VIEW > 0
        on_outline = np.abs(nrm_out(P) @ VIEW) < 0.06            # meridians of the face-on wall coincide with the outline
        if on_outline.mean() > 0.3 or abs(np.sin(az)) < 1e-9:   # face-on wall: its rim lies on the outline -> skip
            continue
        draw(P, vis)
        Pi = inner_pts(P); zin = Pi[:, 2]                          # inner core rim on this wall (dashed, interior)
        draw(Pi, np.zeros(len(Pi), bool))
    # wall-wall / wall-1st-wall interior lines: axis and equatorial radius
    zax = np.linspace(zlo, zhi, 50); draw(np.c_[np.zeros(50), np.zeros(50), zax], np.zeros(50, bool))
    for sgn in (1, -1):
        rad = np.linspace(0, r_(ZC), 50); u = np.array([np.cos(az), np.sin(az)]) * sgn
        draw(np.c_[rad * u[0], rad * u[1], np.full(50, ZC)], np.zeros(50, bool))
# inner core: base circle on the 1st wall (front solid), silhouette: upper dome solid, lower cup right half solid
ein = inner_pts(eq); draw(ein, (ein - C) @ VIEW > 0)
# silhouette of the scaled egg (points where its normal is perpendicular to VIEW), computed on the outer egg then mapped
sil = []
for z in np.linspace(-1, 1, 801):
    p = np.c_[r_(z) * np.cos(th), r_(z) * np.sin(th), np.full_like(th, z)]
    d = nrm_out(p) @ VIEW; i = np.where(np.diff(np.sign(d)) != 0)[0]
    sil += [p[j] for j in i]
sil = inner_pts(np.array(sil))
q = proj(sil - C); order = np.argsort(np.arctan2(q[:, 1], q[:, 0])); sil = sil[order]   # one closed loop
sil = np.vstack([sil, sil[:1]])
solid = (sil[:, 2] >= ZC) | (sil[:, 0] > 0)              # dome solid; cup: right half solid, left half dashed
draw(sil, solid)
fig.savefig(D / "Fig8_icon16_exact_draft.png", dpi=1200, facecolor="white")
fig.savefig(D / "Fig8_icon16_exact.svg", transparent=True)
print("ZC", round(ZC, 3))
