"""Fig. S2: Live (all 2-, 4-, 8-cell PM-segmentation meshes, n = 71) vs Fixed (the 31 SR2200 embryos of Fig. 1g,
embryo label volumes). Same mid cross-section outline method as midsection.py."""
import sys, os, csv, numpy as np, tifffile
from scipy import ndimage
import midsection as MS            # reuses outline-from-points and metrics
M = MS.M
WT = r"<local>/wild type segmentation"
F1 = r"<local>/cavity_vs_embryo_axis_angle_all.csv"
def outline_pts(P):
    axis, _, _ = M.long_axis(P); c = P.mean(0); X = P - c
    t = X @ axis; L = t.max() - t.min(); sel = np.abs(t) <= MS.SLAB * L
    u, v = MS.basis(axis); x, y = X[sel] @ u, X[sel] @ v
    ang = np.arctan2(y, x); rad = np.hypot(x, y)
    e = np.linspace(-np.pi, np.pi, MS.NB + 1); mid = (e[:-1] + e[1:]) / 2; r = np.full(MS.NB, np.nan)
    for k in range(MS.NB):
        m = (ang >= e[k]) & (ang < e[k+1])
        if m.sum(): r[k] = rad[m].max()
    ok = ~np.isnan(r); r = np.interp(mid, mid[ok], r[ok], period=2*np.pi)
    return np.c_[r*np.cos(mid), r*np.sin(mid)]
def fixed_dir(sid):
    if sid.startswith('260206_'): return os.path.join(WT, sid + '_AX')
    if sid == '260214_4cell_1_AX': return os.path.join(WT, sid)
    return os.path.join(WT, sid.split('_')[-2])
rows = []; polys = {}
live = [(r['stage'], r['embryo'].replace('_aligned', '')) for r in csv.DictReader(open(os.path.join(MS.FIG2, M.REF_CSV)))]
for st, nm in live:
    poly = outline_pts(M.read_vertices(M.find_mesh(nm))); rr, sol, a = MS.metrics(poly)
    rows.append(dict(group='Live', stage=st, embryo=nm, ratio=round(rr, 4), solidity=round(sol, 4))); polys[f'Live|{nm}'] = poly
for r in csv.DictReader(open(F1)):
    if r['status'] != 'ok' or r['sample_id'] == '260206_8cell_10': continue
    d = fixed_dir(r['sample_id']); f = os.path.join(d, r['embryo_file'])
    with tifffile.TiffFile(f) as tf:
        img = tf.asarray(); xr = tf.pages[0].tags['XResolution'].value; px = xr[1] / xr[0]; ij = tf.imagej_metadata or {}; sp = ij.get('spacing', px); print('spacing', r['sample_id'], round(px,4), sp, 'given' if 'spacing' in ij else 'MISSING->xy')
    if 'spacing' not in ij:            # z step not recorded in the label image: use the MorphoGraphX mesh (um) instead
        import glob
        P = M.read_vertices(sorted(glob.glob(os.path.join(d, '*.ply')))[0]); print('  -> mesh used for', r['sample_id'])
    else:
        m = img != 0; m = ndimage.binary_fill_holes(m)
        surf = m & ~ndimage.binary_erosion(m)
        z, y, x = np.nonzero(surf); P = np.c_[x * px, y * px, z * sp].astype(float)
    poly = outline_pts(P); rr, sol, a = MS.metrics(poly)
    rows.append(dict(group='Fixed', stage=r['stage'], embryo=r['sample_id'], ratio=round(rr, 4), solidity=round(sol, 4))); polys[f'Fixed|{r["sample_id"]}'] = poly
with open('live_vs_fixed_midsection.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
np.save('live_vs_fixed_outlines.npy', polys, allow_pickle=True)
from scipy.stats import mannwhitneyu
for k in ('ratio', 'solidity'):
    L = [x[k] for x in rows if x['group'] == 'Live']; Fx = [x[k] for x in rows if x['group'] == 'Fixed']
    print(k, 'Live n', len(L), 'med', np.median(L).round(4), 'IQR', np.percentile(L, [25, 75]).round(4), '| Fixed n', len(Fx), 'med', np.median(Fx).round(4), 'IQR', np.percentile(Fx, [25, 75]).round(4), '| p', f'{mannwhitneyu(L, Fx).pvalue:.3g}')
import collections; print(collections.Counter((x['group'], x['stage']) for x in rows))
