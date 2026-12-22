"""Choose the canonical mesh for every Arabidopsis 16-cell specimen and report
per-label volumes, so impurity labels can be identified before any lineage is
built.

Rule: use the mesh-cleaner output (`*_cleaned.vtu`) when the specimen has one,
otherwise the plain `*.vtu` named in metadata.yaml. The `*-1.vtu` / `*-2.vtu`
files are two-label GUI exports, not whole-embryo meshes, and are ignored.
"""
from pathlib import Path
import json
import numpy as np
import pyvista as pv

SPECIMENS = Path(r"<local>/Lineage_Builder_Project"
                 r"\3D_Mesh_Database\01_specimens")
EXCLUDE_SPECIMEN = {"At_Embryo_16cell_Col_007"}   # segmentation quality
OUT = Path(__file__).resolve().parent


def volumes(mesh, lab):
    pts = np.asarray(mesh.points, float)
    tri = np.asarray(mesh.cell_connectivity).reshape(mesh.n_cells, 3)
    v0, v1, v2 = pts[tri[:, 0]], pts[tri[:, 1]], pts[tri[:, 2]]
    sv = np.einsum('ij,ij->i', v0, np.cross(v1, v2)) / 6.0
    out = {}
    for c in sorted(int(x) for x in np.unique(lab) if x != 0):
        out[c] = abs(float(sv[lab == c].sum()))
    return out


rows = []
for d in sorted(SPECIMENS.glob("At_Embryo_16cell_*")):
    if d.name in EXCLUDE_SPECIMEN:
        print(f"[skipped] {d.name}")
        continue
    meshdir = d / "processed" / "meshes"
    cleaned = sorted(meshdir.glob("*_cleaned.vtu"))
    plain = [p for p in meshdir.glob("*.vtu")
             if not p.stem.endswith("_cleaned")
             and not p.stem[-2:-1] == "-"]
    mesh_path = cleaned[0] if cleaned else plain[0]
    m = pv.read(str(mesh_path))
    lab = np.asarray(m.cell_data["Label"], int)
    vol = volumes(m, lab)
    med = float(np.median(list(vol.values())))
    small = {k: round(v, 2) for k, v in vol.items() if v < 0.25 * med}
    rows.append(dict(specimen=d.name, mesh=str(mesh_path.relative_to(d)),
                     n_labels=len(vol), median_volume=round(med, 1),
                     suspect_small_labels=small,
                     volumes={k: round(v, 1) for k, v in vol.items()}))
    print(f"{d.name:<34} {mesh_path.name:<44} n={len(vol):>2} "
          f"median_V={med:8.1f}  suspect={small}")

(OUT / "mesh_selection.json").write_text(json.dumps(rows, indent=2))
print("\nwrote", OUT / "mesh_selection.json")
