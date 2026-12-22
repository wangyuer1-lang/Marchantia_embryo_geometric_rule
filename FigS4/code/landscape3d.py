"""Area of every plane through the centroid of real 2-cell embryos (true 3D shape, not axisymmetric).
Embryo = union of the closed MGX cell meshes, voxelized at 0.5 um. Section area for normal n is the number of
voxels within a slab |n.(p - c)| < h/2 times voxel volume / h (h = 1 um). Normals on a 2-degree grid over the
hemisphere (theta = tilt of the normal from the body axis, phi = azimuth). Local minima: grid points lower than all
8 neighbours (phi periodic; theta = 90 boundary identified antipodally), after 3x3 smoothing; minima deeper than
1% of the minimum area relative to their surroundings are reported."""
import sys, os, csv, numpy as np, vtk
from vtk.util.numpy_support import vtk_to_numpy, numpy_to_vtk
from scipy import ndimage
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
FIG2 = r"<local>/fig2_endcap_radius_paired"
sys.path.insert(0, FIG2); os.chdir(FIG2)
import compute_endcap_radius as M
os.chdir(HERE)
VOX, H = 0.5, 1.0
TH = np.deg2rad(np.arange(0, 91, 2)); PH = np.deg2rad(np.arange(0, 180, 2))   # n and -n identical -> phi in [0,180)
def voxels(path):
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(path); r.Update(); g = r.GetOutput()
    P = vtk_to_numpy(g.GetPoints().GetData()); lo, hi = P.min(0) - 1, P.max(0) + 1
    ax = [np.arange(lo[i], hi[i], VOX) for i in range(3)]
    G = np.stack(np.meshgrid(*ax, indexing='ij'), -1).reshape(-1, 3)
    inside = np.zeros(len(G), bool)
    for k in np.unique(vtk_to_numpy(g.GetCellData().GetArray('Label'))):
        th = vtk.vtkThreshold(); th.SetInputData(g); th.SetInputArrayToProcess(0, 0, 0, 1, 'Label'); th.SetLowerThreshold(k); th.SetUpperThreshold(k); th.Update()
        sf = vtk.vtkGeometryFilter(); sf.SetInputConnection(th.GetOutputPort()); sf.Update()
        pts = vtk.vtkPoints(); pts.SetData(numpy_to_vtk(G.astype(np.float64), deep=True)); pd = vtk.vtkPolyData(); pd.SetPoints(pts)
        se = vtk.vtkSelectEnclosedPoints(); se.SetInputData(pd); se.SetSurfaceData(sf.GetOutput()); se.SetTolerance(1e-4); se.Update()
        inside |= vtk_to_numpy(se.GetOutput().GetPointData().GetArray('SelectedPoints')).astype(bool)
    return G[inside], P
def landscape(V, axis):
    c = V.mean(0); X = V - c
    t = np.array([1., 0, 0]) if abs(axis[0]) < 0.9 else np.array([0, 1., 0]); u = np.cross(axis, t); u /= np.linalg.norm(u); w = np.cross(axis, u)
    A = np.zeros((len(TH), len(PH)))
    for i, th in enumerate(TH):
        for j, ph in enumerate(PH):
            n = np.cos(th) * axis + np.sin(th) * (np.cos(ph) * u + np.sin(ph) * w)
            A[i, j] = np.sum(np.abs(X @ n) < H / 2) * VOX**3 / H
    return A
def local_minima(A, depth=0.01):
    S = ndimage.uniform_filter(np.pad(A, 1, mode='wrap'), 3)[1:-1, 1:-1]   # light smoothing (phi wraps)
    nt, npf = S.shape; mins = []
    for i in range(nt):
        for j in range(npf):
            nb = []
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    if di == dj == 0: continue
                    ii, jj = i + di, (j + dj) % npf
                    if ii < 0: ii, jj = 0, (j + dj + npf // 2) % npf if i == 0 else jj   # theta=0 pole: all phi equivalent
                    if ii >= nt: ii, jj = nt - 1, (jj + npf // 2) % npf                 # beyond 90 deg -> antipode
                    nb.append(S[ii, jj])
            if S[i, j] < min(nb): mins.append((i, j, S[i, j]))
    gmin = S.min(); sig = [m for m in mins if m[2] > gmin * (1 + 1e-9)]
    # depth test: rise from each non-global minimum to the lowest saddle approximated by its 2-ring max-min
    deep = []
    for i, j, v in sig:
        ring = S[max(0, i-3):i+4][:, [(j + d) % npf for d in range(-3, 4)]]
        if ring.max() - v > depth * gmin: deep.append((np.degrees(TH[i]), np.degrees(PH[j]), v / gmin))
    imin = np.unravel_index(np.argmin(S), S.shape)
    return len(mins), deep, (np.degrees(TH[imin[0]]), np.degrees(PH[imin[1]])), S
if __name__ == "__main__":
    names = [r['embryo'].replace('_aligned', '') for r in csv.DictReader(open(os.path.join(FIG2, M.REF_CSV))) if r['stage'] == '2cell']
    rows = []; maps = {}
    for n in names:
        V, P = voxels(M.find_mesh(n)); axis, _, _ = M.long_axis(P)
        A = landscape(V, axis); nm, deep, gpos, S = local_minima(A)
        maps[n] = A / A.min()
        rows.append(dict(embryo=n, n_vox=len(V), global_min_theta=gpos[0], global_min_phi=gpos[1], n_local_minima_raw=nm,
                         n_secondary_minima_deeper_1pct=len(deep), secondary=';'.join(f'{a:.0f}/{b:.0f}/{c:.3f}' for a, b, c in deep),
                         max_over_min=round(A.max() / A.min(), 3)))
        print(rows[-1], flush=True)
    np.save('landscape3d_maps.npy', maps, allow_pickle=True)
    with open('landscape3d_2cell.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
