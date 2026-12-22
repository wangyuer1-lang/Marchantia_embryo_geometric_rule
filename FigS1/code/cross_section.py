"""Fig. S2: cross-sections of mother cells viewed along the body axis.
Mother cell of the 1st division = whole 2-cell embryo outline (zygote shape);
mother cells of the 2nd division = epibasal and hypobasal cells of 2-cell embryos.
Body axis = longest chord of the whole embryo (as in Fig. 2). For each cell, surface vertices are
projected onto the plane perpendicular to the axis; the outline is their convex hull; major/minor
axes from PCA of the projected points; axis lengths = 1st-99th percentile span along each PC.
Longitudinal aspect = embryo length along the axis / transverse major axis (reference)."""
import sys, os, csv, numpy as np, vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial import ConvexHull
FIG2 = r"<local>/fig2_endcap_radius_paired"
sys.path.insert(0, FIG2); HERE = os.getcwd(); os.chdir(FIG2)
import compute_endcap_radius as M
names = [r['embryo'].replace('_aligned', '') for r in csv.DictReader(open(M.REF_CSV)) if r['stage'] == '2cell']
os.chdir(HERE)

def read(path):
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(path); r.Update(); g = r.GetOutput()
    P = vtk_to_numpy(g.GetPoints().GetData()).astype(float)
    lab = vtk_to_numpy(g.GetCellData().GetArray('Label'))
    conn = vtk_to_numpy(g.GetCells().GetConnectivityArray()); off = vtk_to_numpy(g.GetCells().GetOffsetsArray())
    cells = {}
    for k in np.unique(lab):
        idx = np.where(lab == k)[0]
        ids = np.unique(np.concatenate([conn[off[i]:off[i+1]] for i in idx]))
        cells[int(k)] = P[ids]
    return P, cells

def basis(a):
    t = np.array([1., 0, 0]) if abs(a[0]) < 0.9 else np.array([0, 1., 0])
    u = np.cross(a, t); u /= np.linalg.norm(u); return u, np.cross(a, u)

def xsec(pts, axis, c, u, v):
    X = pts - c; q = np.c_[X @ u, X @ v]
    q0 = q - q.mean(0); w, V = np.linalg.eigh(np.cov(q0.T)); V = V[:, ::-1]
    p = q0 @ V
    span = [np.percentile(p[:, i], 99) - np.percentile(p[:, i], 1) for i in (0, 1)]
    hull = q[ConvexHull(q).vertices]
    return span[0], span[1], hull

rows = []; outlines = {}
for nm in names:
    P, cells = read(M.find_mesh(nm))
    axis, _, _ = M.long_axis(P); c = P.mean(0); u, v = basis(axis)
    t = (P - c) @ axis; L = t.max() - t.min()
    # epibasal = cell on the tapered end (smaller end-cap radius), as in Fig. 2
    d = M.process(M.find_mesh(nm)); epi_at_neg = d['epi_pole'].startswith('A')
    cm = {k: ((p - c) @ axis).mean() for k, p in cells.items()}
    ks = sorted(cm, key=cm.get)                      # ks[0] at -axis end
    epi, hyp = (ks[0], ks[-1]) if epi_at_neg else (ks[-1], ks[0])
    rec = dict(embryo=nm, n_cells=len(cells))
    for tag, pts in (('whole', P), ('epibasal', cells[epi]), ('hypobasal', cells[hyp])):
        a, b, hull = xsec(pts, axis, c, u, v)
        rec[f'{tag}_major_um'] = round(a, 3); rec[f'{tag}_minor_um'] = round(b, 3); rec[f'{tag}_ratio'] = round(a / b, 4)
        outlines[(nm, tag)] = hull
    rec['length_um'] = round(L, 3); rec['longitudinal_ratio'] = round(L / rec['whole_major_um'], 4)
    rows.append(rec)
with open('cross_section_2cell.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
np.save('outlines.npy', {f'{k[0]}|{k[1]}': v for k, v in outlines.items()}, allow_pickle=True)
import statistics as st
for k in ('n_cells', 'whole_ratio', 'epibasal_ratio', 'hypobasal_ratio', 'longitudinal_ratio'):
    vals = [r[k] for r in rows]; print(k, 'median', st.median(vals), 'IQR', np.percentile(vals, [25, 75]).round(3), 'range', min(vals), max(vals))
