"""Competition between equal volume (EV) and minimum area (MA) in the first division.
For each 2-cell embryo: axisymmetric profile from its surface (tapered end at low z, rounded end at high z);
per-cell volumes from the closed MGX cell meshes; the observed split fraction of the tapered-side (epibasal) cell
locates the equivalent transverse plane z_obs (cumulative volume from the tapered end). Compare its transverse
area with that of the equal-volume plane z_half, and with the direction in which the area decreases."""
import sys, os, csv, numpy as np, vtk
from vtk.util.numpy_support import vtk_to_numpy
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
FIG2 = r"<local>/fig2_endcap_radius_paired"
sys.path.insert(0, FIG2); os.chdir(FIG2)
import compute_endcap_radius as M
os.chdir(HERE)
from axial_profiles import embryo_profile
TILT = {r['embryo'].replace('_aligned', ''): float(r['angle_1st_vs_bodyaxis']) for r in csv.DictReader(open(r"<local>/realwall_first_vs_bodyaxis.csv"))}
def cells(path):
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(path); r.Update(); g = r.GetOutput()
    out = {}
    for k in np.unique(vtk_to_numpy(g.GetCellData().GetArray('Label'))):
        th = vtk.vtkThreshold(); th.SetInputData(g); th.SetInputArrayToProcess(0, 0, 0, 1, 'Label')
        th.SetLowerThreshold(k); th.SetUpperThreshold(k); th.Update()
        sf = vtk.vtkGeometryFilter(); sf.SetInputConnection(th.GetOutputPort()); sf.Update()
        tri = vtk.vtkTriangleFilter(); tri.SetInputConnection(sf.GetOutputPort()); tri.Update()
        mp = vtk.vtkMassProperties(); mp.SetInputConnection(tri.GetOutputPort()); mp.Update()
        P = vtk_to_numpy(tri.GetOutput().GetPoints().GetData())
        out[int(k)] = (mp.GetVolume(), P.mean(0))
    return out
names = [r['embryo'].replace('_aligned', '') for r in csv.DictReader(open(os.path.join(FIG2, M.REF_CSV))) if r['stage'] == '2cell']
rows = []
for n in names:
    mesh = M.find_mesh(n); P = M.read_vertices(mesh)
    z, r = embryo_profile(P)                       # oriented: tapered end at z[0]
    axis, _, _ = M.long_axis(P); c = P.mean(0)
    # sign: in embryo_profile, raw t = (P-c).axis; it flips if the wide end was at low t
    t = (P - c) @ axis
    e = np.linspace(t.min(), t.max(), 41); rr = [np.percentile(np.linalg.norm((P - c)[(t >= a) & (t <= b)] - np.outer(t[(t >= a) & (t <= b)], axis), axis=1), 95) for a, b in zip(e[:-1], e[1:])]
    flip = np.mean(rr[:20]) > np.mean(rr[20:])
    C = cells(mesh); ks = list(C)
    pos = {k: ((C[k][1] - c) @ axis) * (-1 if flip else 1) for k in ks}
    taper_k = min(ks, key=lambda k: pos[k]); Vt = sum(C[k][0] for k in ks); f_taper = C[taper_k][0] / Vt
    a = np.pi * r**2; V = np.r_[0, np.cumsum((a[1:] + a[:-1]) / 2 * np.diff(z))]; V /= V[-1]
    z_half = np.interp(0.5, V, z); z_obs = np.interp(f_taper, V, z)
    A = lambda zz: np.interp(zz, z, a)
    L = z[-1] - z[0]
    rows.append(dict(embryo=n, tilt_deg=TILT.get(n, np.nan), tapered_cell_fraction=round(f_taper, 4),
                     shift_toward_rounded=round((z_obs - z_half) / L, 4), area_obs_over_half=round(A(z_obs) / A(z_half), 4),
                     area_slope_at_half=round(float(np.gradient(a, z)[np.searchsorted(z, z_half)] * L / A(z_half)), 3)))
with open('ev_vs_ma_2cell.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
R = rows
ft = np.array([x['tapered_cell_fraction'] for x in R]); ar = np.array([x['area_obs_over_half'] for x in R]); sl = np.array([x['area_slope_at_half'] for x in R]); tl = np.array([x['tilt_deg'] for x in R])
print('n', len(R)); print('tapered-end cell volume fraction: median', np.median(ft).round(3), 'IQR', np.percentile(ft, [25, 75]).round(3), '| >0.5 in', (ft > 0.5).sum())
print('area slope at the equal-volume plane (+ = area grows toward rounded end): median', np.median(sl), 'positive in', (sl > 0).sum())
print('observed-split transverse area / equal-volume area: median', np.median(ar).round(4), '| <1 in', (ar < 1).sum(), 'of', len(ar))
m = tl < 30; print('near-transverse (tilt<30) n', m.sum(), ': area ratio <1 in', (ar[m] < 1).sum(), ', median', np.median(ar[m]).round(4), '| tapered fraction median', np.median(ft[m]).round(3))
from scipy.stats import wilcoxon; print('Wilcoxon area ratio vs 1 (all):', wilcoxon(ar - 1).pvalue, '| tapered fraction vs 0.5:', wilcoxon(ft - 0.5).pvalue)
