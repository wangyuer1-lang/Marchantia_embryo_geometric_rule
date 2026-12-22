"""
Recompute embryo end-cap radius from the 3D surface MESH (.vtu).

Long axis = LONGEST CHORD (the two farthest surface points), computed exactly via
the convex hull. This replaces PCA, which was unreliable here because:
  - the mesh contains internal cell-division walls that bias the covariance,
  - PCA weights by vertex density (non-uniform meshing), and
  - embryos are only mildly elongated, so the PCA long axis is unstable.
The longest chord only depends on the outermost points, so it is immune to all
three and matches the apical-basal long axis.

For each embryo:
  1. read surface vertices (real micron coordinates)
  2. long axis = unit vector between the two farthest hull points
  3. project vertices onto the axis, take the 10% axial cap at each pole
  4. cap radius = mean perpendicular distance of cap vertices from the axis
  5. preliminary labels: tapered (smaller-R) pole -> Epibasal, rounded -> Hypobasal
     (each one is checked and flipped manually; see `verified` column)

Output: endcap_radius_longaxis_per_embryo.csv  (old files kept as reference)
"""
import csv, os, glob
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial import ConvexHull

ROOT = r"<local>/PM segmentation"
REF_CSV = "endcap_radius_10pct_per_embryo.csv"
OUT_CSV = "endcap_radius_longaxis_per_embryo.csv"
CAP_FRACTION = 0.10

def find_mesh(name):
    if name == '8 cell_251022_1_A1_dup1':   # 2026-11-12: only meshed in MGX_VTU (MGX and PM-segmentation meshes give identical values for 251022_1_A1)
        return r"<local>/12345678__mgx.vtu"
    d = os.path.join(ROOT, name)
    if not os.path.isdir(d):
        return None
    for ext in ('.vtu', '.ply'):
        cand = glob.glob(os.path.join(d, '*' + ext))
        base = {os.path.basename(f): f for f in cand}
        ns = name.replace(' ', '')
        for key in (name + ext, name + '_snake' + ext, ns + ext):
            if key in base:
                return base[key]
        if len(cand) == 1:
            return cand[0]
        for f in cand:
            if ns.lower() in os.path.basename(f).replace(' ', '').lower():
                return f
    return None

def read_vertices(path):
    if path.lower().endswith('.vtu'):
        r = vtk.vtkXMLUnstructuredGridReader()
    else:
        r = vtk.vtkPLYReader()
    r.SetFileName(path); r.Update()
    return vtk_to_numpy(r.GetOutput().GetPoints().GetData()).astype(float)

def long_axis(pts):
    """Unit vector of the longest chord (two farthest points), exact via convex hull."""
    h = ConvexHull(pts)
    hp = pts[h.vertices]
    # exact farthest pair among hull vertices (hull is small)
    diff = hp[:, None, :] - hp[None, :, :]
    d2 = (diff ** 2).sum(-1)
    i, j = np.unravel_index(np.argmax(d2), d2.shape)
    v = hp[j] - hp[i]
    return v / np.linalg.norm(v), hp[i], hp[j]

def cap_radius(pts_c, axis_dir, t, t_lo, t_hi):
    sel = (t >= t_lo) & (t <= t_hi)
    p = pts_c[sel]
    proj = np.outer(p @ axis_dir, axis_dir)
    perp = np.linalg.norm(p - proj, axis=1)
    return float(perp.mean()), int(sel.sum())

def process(path):
    pts = read_vertices(path)
    axis, pa, pb = long_axis(pts)
    centroid = pts.mean(0)
    Xc = pts - centroid
    t = Xc @ axis
    L = t.max() - t.min()
    cap = CAP_FRACTION * L
    t0, t1 = t.min(), t.max()
    rA, nA = cap_radius(Xc, axis, t, t0, t0 + cap)
    rB, nB = cap_radius(Xc, axis, t, t1 - cap, t1)
    poleA_c = pts[t <= t0 + cap].mean(0)
    poleB_c = pts[t >= t1 - cap].mean(0)
    if rA <= rB:
        R_epi, R_hyp = rA, rB
        epi_pole, hyp_pole = 'A(-axis)', 'B(+axis)'
        epi_c, hyp_c = poleA_c, poleB_c
    else:
        R_epi, R_hyp = rB, rA
        epi_pole, hyp_pole = 'B(+axis)', 'A(-axis)'
        epi_c, hyp_c = poleB_c, poleA_c
    return dict(axis_len=L, axis=axis, n_vertices=len(pts),
               R_epibasal=R_epi, R_hypobasal=R_hyp,
               R_poleA=rA, R_poleB=rB, n_poleA=nA, n_poleB=nB,
               epi_pole=epi_pole, hyp_pole=hyp_pole,
               epi_centroid=epi_c, hyp_centroid=hyp_c)

def main():
    rows = list(csv.DictReader(open(REF_CSV)))
    out = []
    for r in rows:
        name = r['embryo'].replace('_aligned', '')
        # 2026-11-12: dup1 is a second embryo, no longer skipped; its mesh is only in MGX_VTU/8cell
        m = find_mesh(name)
        if not m:
            print('SKIP (no mesh):', name); continue
        d = process(m)
        out.append(dict(
            stage=r['stage'], embryo=name, mesh=os.path.basename(m),
            axis_len_longchord=round(d['axis_len'], 4),
            axis_len_bbox_old=r['axis_len'],
            cap_fraction=CAP_FRACTION,
            R_hypobasal=round(d['R_hypobasal'], 4),
            R_epibasal=round(d['R_epibasal'], 4),
            R_poleA=round(d['R_poleA'], 4),
            R_poleB=round(d['R_poleB'], 4),
            n_poleA=d['n_poleA'], n_poleB=d['n_poleB'],
            epibasal_pole=d['epi_pole'], hypobasal_pole=d['hyp_pole'],
            epi_centroid_xyz=';'.join(f'{x:.2f}' for x in d['epi_centroid']),
            hyp_centroid_xyz=';'.join(f'{x:.2f}' for x in d['hyp_centroid']),
            axis_xyz=';'.join(f'{x:.4f}' for x in d['axis']),
            assign_rule='tapered=Epibasal (preliminary, verify)',
            verified='',
        ))
    with open(OUT_CSV, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
        w.writeheader(); w.writerows(out)
    print(f'Wrote {OUT_CSV}: {len(out)} embryos')
    return out

if __name__ == '__main__':
    main()
