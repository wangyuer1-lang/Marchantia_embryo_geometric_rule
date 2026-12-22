"""Exact centroid-plane section areas: cut each closed MGX cell surface with the plane (vtkCutter), triangulate the
cut contours (vtkContourTriangulator) and sum the areas over the two cells. Embryo centroid = volume-weighted mean of
cell centroids (vtkMassProperties volumes; centroids from vtkCenterOfMass weighted by... use integrated cell centres).
Directions on the same 2-degree (theta, phi) grid; persistence of minima on the projective sphere."""
import sys, os, csv, numpy as np, vtk
from vtk.util.numpy_support import vtk_to_numpy
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
FIG2 = r"<local>/fig2_endcap_radius_paired"
sys.path.insert(0, FIG2); os.chdir(FIG2)
import compute_endcap_radius as M
os.chdir(HERE)
TH = np.deg2rad(np.arange(0, 91, 2)); PH = np.deg2rad(np.arange(0, 180, 2))
def cell_surfaces(path):
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(path); r.Update(); g = r.GetOutput(); out = []
    for k in np.unique(vtk_to_numpy(g.GetCellData().GetArray('Label'))):
        th = vtk.vtkThreshold(); th.SetInputData(g); th.SetInputArrayToProcess(0, 0, 0, 1, 'Label'); th.SetLowerThreshold(k); th.SetUpperThreshold(k); th.Update()
        sf = vtk.vtkGeometryFilter(); sf.SetInputConnection(th.GetOutputPort()); sf.Update()
        tr = vtk.vtkTriangleFilter(); tr.SetInputConnection(sf.GetOutputPort()); tr.Update(); s = tr.GetOutput()
        mp = vtk.vtkMassProperties(); mp.SetInputData(s); mp.Update()
        # volume centroid via divergence theorem over triangles
        P = vtk_to_numpy(s.GetPoints().GetData()); T = vtk_to_numpy(s.GetPolys().GetData()).reshape(-1, 4)[:, 1:]
        a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]; v6 = np.einsum('ij,ij->i', a, np.cross(b, c))
        vol = v6.sum() / 6; cen = ((a + b + c) * v6[:, None]).sum(0) / (24 * vol)
        out.append((s, abs(vol), cen))
    return out
def section_area(surfs, origin, n):
    tot = 0.0
    for s, _, _ in surfs:
        pl = vtk.vtkPlane(); pl.SetOrigin(*origin); pl.SetNormal(*n)
        cu = vtk.vtkCutter(); cu.SetInputData(s); cu.SetCutFunction(pl); cu.Update()
        if cu.GetOutput().GetNumberOfPoints() == 0: continue
        ct = vtk.vtkContourTriangulator(); ct.SetInputConnection(cu.GetOutputPort()); ct.Update()
        mp = vtk.vtkMassProperties(); mp.SetInputConnection(ct.GetOutputPort()); mp.Update(); tot += mp.GetSurfaceArea()
    return tot
if __name__ == "__main__":
    names = [r['embryo'].replace('_aligned', '') for r in csv.DictReader(open(os.path.join(FIG2, M.REF_CSV))) if r['stage'] == '2cell']
    maps = {}
    for n in names:
        mesh = M.find_mesh(n); surfs = cell_surfaces(mesh); P = M.read_vertices(mesh); axis, _, _ = M.long_axis(P)
        V = sum(v for _, v, _ in surfs); c = sum(v * cc for _, v, cc in surfs) / V
        t = np.array([1., 0, 0]) if abs(axis[0]) < 0.9 else np.array([0, 1., 0]); u = np.cross(axis, t); u /= np.linalg.norm(u); w = np.cross(axis, u)
        A = np.zeros((len(TH), len(PH)))
        for i, th in enumerate(TH):
            for j, ph in enumerate(PH):
                if i == 0 and j > 0: A[i, j] = A[0, 0]; continue
                A[i, j] = section_area(surfs, c, np.cos(th) * axis + np.sin(th) * (np.cos(ph) * u + np.sin(ph) * w))
        maps[n] = A / A.min(); print(n, 'min at theta', np.degrees(TH[np.unravel_index(A.argmin(), A.shape)[0]]), 'max/min', round(A.max() / A.min(), 3), flush=True)
    np.save('landscape_exact_maps.npy', maps, allow_pickle=True)
