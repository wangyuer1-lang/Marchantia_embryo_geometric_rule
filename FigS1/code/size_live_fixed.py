"""Body-axis length (longest chord) and embryo volume: live (all 71 PM-segmentation embryos, sum of closed MGX cell
volumes) vs fixed (the 31 embryos of Fig. 1g; voxel count of the embryo label x voxel volume, z step from the
image or, if missing, from crop.tif)."""
import sys, os, csv, glob, numpy as np, tifffile, vtk
from vtk.util.numpy_support import vtk_to_numpy
FIG2 = r"<local>/fig2_endcap_radius_paired"
sys.path.insert(0, FIG2); HERE = os.getcwd(); os.chdir(FIG2)
import compute_endcap_radius as M
live = [(r['stage'], r['embryo'].replace('_aligned', '')) for r in csv.DictReader(open(M.REF_CSV))]
os.chdir(HERE)
WT = r"<local>/wild type segmentation"
F1 = r"<local>/cavity_vs_embryo_axis_angle_all.csv"
def live_volume(path):
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(path); r.Update(); g = r.GetOutput(); V = 0
    for k in np.unique(vtk_to_numpy(g.GetCellData().GetArray('Label'))):
        th = vtk.vtkThreshold(); th.SetInputData(g); th.SetInputArrayToProcess(0, 0, 0, 1, 'Label'); th.SetLowerThreshold(k); th.SetUpperThreshold(k); th.Update()
        sf = vtk.vtkGeometryFilter(); sf.SetInputConnection(th.GetOutputPort()); tr = vtk.vtkTriangleFilter(); tr.SetInputConnection(sf.GetOutputPort())
        mp = vtk.vtkMassProperties(); mp.SetInputConnection(tr.GetOutputPort()); mp.Update(); V += mp.GetVolume()
    return V
def fdir(sid):
    if sid.startswith('260206_'): return os.path.join(WT, sid + '_AX')
    if sid == '260214_4cell_1_AX': return os.path.join(WT, sid)
    return os.path.join(WT, sid.split('_')[-2])
rows = []
for st, n in live:
    m = M.find_mesh(n); P = M.read_vertices(m); ax, a, b = M.long_axis(P)
    rows.append(dict(group='Live', stage=st, embryo=n, length_um=round(float(np.linalg.norm(b - a)), 2), volume_um3=round(live_volume(m), 1)))
for r in csv.DictReader(open(F1)):
    if r['status'] != 'ok' or r['sample_id'] == '260206_8cell_10': continue
    d = fdir(r['sample_id'])
    with tifffile.TiffFile(os.path.join(d, r['embryo_file'])) as tf:
        img = tf.asarray(); xr = tf.pages[0].tags['XResolution'].value; px = xr[1] / xr[0]; ij = tf.imagej_metadata or {}
    if 'spacing' in ij: dz = ij['spacing']
    else:
        with tifffile.TiffFile(os.path.join(d, 'crop.tif')) as tc: dz = tc.series[0].shape[0] * tc.imagej_metadata['spacing'] / img.shape[0]
    mask = img != 0; vol = mask.sum() * px * px * dz
    z, y, x = np.nonzero(mask); Pm = np.c_[x * px, y * px, z * dz].astype(float)
    ax, a, b = M.long_axis(Pm[np.random.default_rng(0).choice(len(Pm), min(len(Pm), 60000), replace=False)])
    rows.append(dict(group='Fixed', stage=r['stage'], embryo=r['sample_id'], length_um=round(float(np.linalg.norm(b - a)), 2), volume_um3=round(float(vol), 1)))
with open('size_live_fixed.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
from scipy.stats import mannwhitneyu
for sel, lab in ((lambda r: True, 'all stages'), (lambda r: r['stage'] == '4cell', '4-cell only'), (lambda r: r['stage'] == '8cell', '8-cell only')):
    for k in ('length_um', 'volume_um3'):
        L = [r[k] for r in rows if r['group'] == 'Live' and sel(r)]; F = [r[k] for r in rows if r['group'] == 'Fixed' and sel(r)]
        print(lab, k, 'Live n', len(L), 'med', np.median(L).round(1), '| Fixed n', len(F), 'med', np.median(F).round(1), '| ratio', round(np.median(F) / np.median(L), 3), '| p', f'{mannwhitneyu(L, F).pvalue:.2g}')
