import sys, warnings, numpy as np
warnings.filterwarnings("ignore")
sys.path.insert(0, r"<local>/fig5-draft-20261020")
import sections as S, pyvista as pv, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from scipy.spatial import ConvexHull, cKDTree
OUT = r"<local>/sec15"
unit = lambda v: v/np.linalg.norm(v)
m = pv.read(sys.argv[1]); TAG = sys.argv[2]
cells = {c: s for c, s in S.cells_of(m).items() if abs(s.volume) > 50}
allpts = np.vstack([np.asarray(s.points) for s in cells.values()])

def exterior_frac(c):
    s = cells[c].compute_cell_sizes(); ctr = np.asarray(s.cell_centers().points); ar = np.asarray(s.cell_data["Area"])
    P = np.asarray(cells[c].points); h = np.median(cKDTree(P).query(P, k=2)[0][:, 1])
    d, _ = cKDTree(np.vstack([np.asarray(cells[o].points) for o in cells if o != c])).query(ctr)
    return ar[d > 4*h].sum()/ar.sum()
ext = {c: exterior_frac(c) for c in cells}
inner = {c for c, f in ext.items() if f < 0.01}
print("cells", len(cells), "volumes", {c: round(abs(s.volume)) for c, s in sorted(cells.items())})
print("exposed fraction %", {c: round(100*f, 1) for c, f in sorted(ext.items(), key=lambda x: x[1])})
print("inner", sorted(inner))

H = allpts[ConvexHull(allpts).vertices]; D = ((H[:, None]-H[None])**2).sum(-1); i, j = np.unravel_index(D.argmax(), D.shape)
axis = unit(H[i]-H[j])
if S.endcap_radius(allpts, axis, -1) > S.endcap_radius(allpts, axis, 1): axis = -axis     # hypobasal (rounder end) up
ec = allpts.mean(0); ic = np.mean([S.centroid(cells[c]) for c in inner], 0) if inner else ec

def cut(n, org, sub=None):
    ex = np.cross(n, axis); out = {}
    for c, s in (sub or cells).items():
        sl = s.slice(normal=n, origin=org)
        if not sl.n_points: continue
        L = [q for q in (np.c_[(lp-ec)@ex, (lp-ec)@axis] for lp in S.loops(sl))
             if 0.5*abs(np.dot(q[:-1, 0], q[1:, 1])-np.dot(q[1:, 0], q[:-1, 1])) >= 0.5]
        if L: out[c] = L
    return out
area = lambda P: sum(0.5*abs(np.dot(q[:-1, 0], q[1:, 1])-np.dot(q[1:, 0], q[:-1, 1])) for L in P.values() for q in L)
# no lineage file for this model: rotation about the body axis that cuts the most inner area (same rule as std2.py)
tmp = np.array([1.0, 0, 0]) if abs(axis[0]) < 0.9 else np.array([0, 1.0, 0]); u0 = unit(np.cross(axis, tmp)); v0 = np.cross(axis, u0)
best = None
for ang in np.deg2rad(np.arange(0, 180, 3)):
    n = np.cos(ang)*u0+np.sin(ang)*v0; P = cut(n, ec+n*((ic-ec)@n), {c: cells[c] for c in (inner or cells)})
    if best is None or area(P) > best[0]: best = (area(P), n)
n_max = best[1]
views = []
for k, ang in enumerate(np.arange(0, 180, 30)):
    a = np.deg2rad(ang); n = np.cos(a)*n_max+np.sin(a)*unit(np.cross(axis, n_max))
    P = cut(n, ec+n*((ic-ec)@n)); views.append((ang, P))

def draw(ax, P):
    ni = 0
    for c, L in P.items():
        for q in L: ax.add_patch(Polygon(q, closed=True, fc="#D9700E" if c in inner else "#F9E3CE", ec="#4D4D4D", lw=0.8, joinstyle="round"))
        ni += c in inner
    ax.set_aspect("equal"); ax.axis("off"); ax.autoscale_view()
    return ni
fig, axs = plt.subplots(1, 6, figsize=(14, 3))
for ax, (ang, P) in zip(axs, views):
    ni = draw(ax, P); ax.set_title(f"rotated {ang}°: {ni} inner cut", fontsize=8)
fig.suptitle("Sections through the inner-cell centroid, containing the body axis (hypobasal up); 0° = most inner area", fontsize=9)
plt.tight_layout(); plt.savefig(OUT+rf"\candidates_{TAG}.png", dpi=150)
# main figure: 0° view (most inner area), Fig. 5a style
fig, ax = plt.subplots(figsize=(3.2, 3.6))
VI = int(sys.argv[3]) if len(sys.argv) > 3 else 0
ni = draw(ax, views[VI][1])
ax.text(0.5, -0.04, f"{len(inner)} inner cell{'s' if len(inner) != 1 else ''}", transform=ax.transAxes, ha="center", va="top", fontsize=13, family="Times New Roman")
plt.savefig(OUT+rf"\section_{TAG}_rot{views[VI][0]}.png", dpi=300, bbox_inches="tight", facecolor="white")
print("section cuts inner:", ni, "of", len(inner))

import json
json.dump({"inner":sorted(int(c) for c in inner),"rot":int(views[VI][0]),"polys":{str(c):[q.tolist() for q in L] for c,L in views[VI][1].items()}},open(OUT+rf"\polys_{TAG}_rot{views[VI][0]}.json","w"))
