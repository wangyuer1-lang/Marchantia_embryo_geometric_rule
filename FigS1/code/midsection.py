"""Fig. S2 (revised): mid cross-section of the whole embryo perpendicular to the body axis.
Body axis = longest chord. Surface vertices within +-5% of the embryo length around the centroid plane are
taken; in 90 angular bins around the axis the outermost radius gives the outline, which keeps concavities.
Metrics: major/minor ratio (1st-99th percentile spans of the outline along its principal axes) and
solidity = outline area / convex-hull area (1 = no concavity).
Groups: live 2-cell (PM segmentation), live 4-cell, fixed SR2200 4-cell (wild type segmentation)."""
import sys, os, glob, csv, numpy as np
from scipy.spatial import ConvexHull
FIG2 = r"<local>/fig2_endcap_radius_paired"
sys.path.insert(0, FIG2); HERE = os.getcwd(); os.chdir(FIG2)
import compute_endcap_radius as M
names = {s: [r['embryo'].replace('_aligned', '') for r in csv.DictReader(open(M.REF_CSV)) if r['stage'] == s] for s in ('2cell', '4cell')}
os.chdir(HERE)
WT = r"<local>/wild type segmentation"
FIXED4 = [d for d in sorted(os.listdir(WT)) if '_4cell_' in d and glob.glob(os.path.join(WT, d, '*.ply'))]
NB = 90; SLAB = 0.05
def basis(a):
    t = np.array([1., 0, 0]) if abs(a[0]) < 0.9 else np.array([0, 1., 0])
    u = np.cross(a, t); u /= np.linalg.norm(u); return u, np.cross(a, u)
def outline(path):
    P = M.read_vertices(path); axis, _, _ = M.long_axis(P); c = P.mean(0); X = P - c
    t = X @ axis; L = t.max() - t.min(); sel = np.abs(t) <= SLAB * L
    u, v = basis(axis); x, y = X[sel] @ u, X[sel] @ v
    ang = np.arctan2(y, x); rad = np.hypot(x, y)
    edges = np.linspace(-np.pi, np.pi, NB + 1); mid = (edges[:-1] + edges[1:]) / 2
    r = np.full(NB, np.nan)
    for k in range(NB):
        m = (ang >= edges[k]) & (ang < edges[k + 1])
        if m.sum(): r[k] = rad[m].max()
    ok = ~np.isnan(r); r = np.interp(mid, mid[ok], r[ok], period=2 * np.pi)
    poly = np.c_[r * np.cos(mid), r * np.sin(mid)]
    return poly
def metrics(poly):
    pc = np.vstack([poly, poly[:1]])
    area = 0.5 * abs(np.dot(pc[:-1, 0], pc[1:, 1]) - np.dot(pc[1:, 0], pc[:-1, 1]))
    hull = ConvexHull(poly).volume
    q = poly - poly.mean(0); w, V = np.linalg.eigh(np.cov(q.T)); p = q @ V
    s = [np.percentile(p[:, i], 99) - np.percentile(p[:, i], 1) for i in (0, 1)]
    return max(s) / min(s), area / hull, area
rows = []; polys = {}
for grp, items in (('Live 2-cell', [(n, M.find_mesh(n)) for n in names['2cell']]),
                   ('Live 4-cell', [(n, M.find_mesh(n)) for n in names['4cell']]),
                   ('Fixed 4-cell', [(d, sorted(glob.glob(os.path.join(WT, d, '*.ply')))[0]) for d in FIXED4])):
    for nm, path in items:
        poly = outline(path); r, sol, a = metrics(poly)
        rows.append(dict(group=grp, embryo=nm, mesh=os.path.basename(path), ratio=round(r, 4), solidity=round(sol, 4), area_um2=round(a, 1)))
        polys[f'{grp}|{nm}'] = poly
with open('midsection_metrics.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
np.save('midsection_outlines.npy', polys, allow_pickle=True)
from scipy.stats import mannwhitneyu
for g in ('Live 2-cell', 'Live 4-cell', 'Fixed 4-cell'):
    R = [x['ratio'] for x in rows if x['group'] == g]; S = [x['solidity'] for x in rows if x['group'] == g]
    print(g, 'n', len(R), 'ratio med', np.median(R).round(3), 'IQR', np.percentile(R, [25, 75]).round(3), '| solidity med', np.median(S).round(4), 'min', min(S))
for k in ('ratio', 'solidity'):
    L = [x[k] for x in rows if x['group'] == 'Live 4-cell']; F = [x[k] for x in rows if x['group'] == 'Fixed 4-cell']
    print(k, 'live4 vs fixed4 MWU p', f'{mannwhitneyu(L, F).pvalue:.3g}')
