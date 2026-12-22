"""Whole-embryo cross-section (viewed along the longest chord) major/minor ratio:
live membrane-marker embryos (PM segmentation) vs fixed SR2200 embryos (wild type segmentation), 4- and 8-cell."""
import sys, os, glob, csv, numpy as np, vtk
from vtk.util.numpy_support import vtk_to_numpy
FIG2 = r"<local>/fig2_endcap_radius_paired"
sys.path.insert(0, FIG2); HERE = os.getcwd(); os.chdir(FIG2)
import compute_endcap_radius as M
live = {s: [r['embryo'].replace('_aligned', '') for r in csv.DictReader(open(M.REF_CSV)) if r['stage'] == s] for s in ('4cell', '8cell')}
os.chdir(HERE)
WT = r"<local>/wild type segmentation"
def wt_mesh(d):
    for ext in ('.vtu', '.ply'):
        c = sorted(glob.glob(os.path.join(WT, d, '*' + ext)))
        if c: return c[0]
def basis(a):
    t = np.array([1., 0, 0]) if abs(a[0]) < 0.9 else np.array([0, 1., 0])
    u = np.cross(a, t); u /= np.linalg.norm(u); return u, np.cross(a, u)
def ratio(path):
    P = M.read_vertices(path); axis, _, _ = M.long_axis(P); u, v = basis(axis)
    q = np.c_[(P - P.mean(0)) @ u, (P - P.mean(0)) @ v]; q -= q.mean(0)
    w, V = np.linalg.eigh(np.cov(q.T)); p = q @ V
    s = [np.percentile(p[:, i], 99) - np.percentile(p[:, i], 1) for i in (0, 1)]
    return max(s) / min(s), len(P)
rows = []
for st in ('4cell', '8cell'):
    for nm in live[st]:
        r, n = ratio(M.find_mesh(nm)); rows.append(dict(stage=st, group='Live', embryo=nm, ratio=round(r, 4), mesh=os.path.basename(M.find_mesh(nm))))
    for d in sorted(x for x in os.listdir(WT) if f'_{st}_' in x):
        m = wt_mesh(d)
        if not m: print('no mesh', d); continue
        r, n = ratio(m); rows.append(dict(stage=st, group='Fixed', embryo=d, ratio=round(r, 4), mesh=os.path.basename(m)))
with open('fixed_vs_live_cross_section.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
from scipy.stats import mannwhitneyu
for st in ('4cell', '8cell'):
    L = [r['ratio'] for r in rows if r['stage'] == st and r['group'] == 'Live']; F = [r['ratio'] for r in rows if r['stage'] == st and r['group'] == 'Fixed']
    print(st, 'live n', len(L), 'median', np.median(L).round(3), '| fixed n', len(F), 'median', np.median(F).round(3), '| MWU p', f"{mannwhitneyu(L, F).pvalue:.3g}")
print(set(r['mesh'] for r in rows if r['group']=='Fixed'))
