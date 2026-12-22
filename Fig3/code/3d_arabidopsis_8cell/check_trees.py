"""Build (bidirectional, as the GUI) and check the lineage of the 8 Arabidopsis 8-cell embryos. Read-only on meshes.

For a tree ((a|b)|(c|d)) | ((e|f)|(g|h)):  W2 = wall between the two halves, W3 = wall between the two columns of a
half, W4 = wall inside each leaf pair. Expected for the apical-cell lineage: W2 and W3 vertical (contain the body
axis), W4 transverse (normal parallel to the body axis), the four W4 walls parallel to each other.
Body axis: the flat basal cap (suspensor attachment face) - for each of the three octant-wall normals n and both
signs, the exterior faces whose outward normal lies within 30 deg of +-n; the flattest such cap (smallest residual
off its own best-fit plane, relative to its radius) marks the basal end.
Renders a QC image per embryo coloured by leaf pair, viewed side-on and from the basal end.
"""
import sys, os, json
sys.path.insert(0, r"<local>/plant_cell_lineage_builder_v12")
import numpy as np, pandas as pd, pyvista as pv
from scipy.spatial import cKDTree
from lineage_builder.engine import build_tree_bidirectional

MESH_DIR = r"<local>/8 cell"
NAMES = ["08c_Col0_598", "08c_Col0_609", "08c_Col0_656", "8c_Col_005", "8c_Col_008", "8c_Col_014", "08c_Col_122", "08c_Col_144"]
OUT = os.path.dirname(os.path.abspath(__file__))
unit = lambda v: v / (np.linalg.norm(v) + 1e-12)
acute = lambda a, b: float(np.degrees(np.arccos(abs(float(np.clip(np.dot(unit(a), unit(b)), -1, 1))))))


def tri_geom(m):
    pts = np.asarray(m.points, float)
    try:
        tri = np.asarray(m.cell_connectivity).reshape(m.n_cells, 3)
    except Exception:
        tri = np.asarray(m.cells).reshape(m.n_cells, 4)[:, 1:]
    v0, v1, v2 = pts[tri[:, 0]], pts[tri[:, 1]], pts[tri[:, 2]]
    nr = np.cross(v1 - v0, v2 - v0)
    return (v0 + v1 + v2) / 3.0, nr / (np.linalg.norm(nr, axis=1)[:, None] + 1e-12), 0.5 * np.linalg.norm(nr, axis=1)


def wall(cen, lab, A, B, h):
    iA = np.where(np.isin(lab, list(A)))[0]; iB = np.where(np.isin(lab, list(B)))[0]
    d, _ = cKDTree(cen[iB]).query(cen[iA], k=1)
    for eps in (0.25, 0.5, 1.0):
        w = cen[iA][d < eps * h]
        if len(w) >= 10:
            break
    X = w - w.mean(0)
    return unit(np.linalg.eigh(X.T @ X)[1][:, 0]), len(w)


def leaves(tm, n):
    return [n] if n not in tm else leaves(tm, tm[n][0]) + leaves(tm, tm[n][1])


def structure(tm):
    root = max(tm)                                    # root id is the largest internal id in these builds
    kids = [k for k in tm if k not in {c for v in tm.values() for c in v}]
    root = kids[0]
    h1, h2 = tm[root]
    halves = [leaves(tm, h1), leaves(tm, h2)]
    cols = [[leaves(tm, c) for c in tm[h]] if h in tm else [] for h in (h1, h2)]
    return halves, cols


def analyse(name, tm, m):
    lab = np.asarray(m.cell_data["Label"], int)
    cen, nrm, area = tri_geom(m); h = float(np.sqrt(area.mean())); O = cen.mean(0)
    halves, cols = structure(tm)
    nW2, _ = wall(cen, lab, halves[0], halves[1], h)
    nW3 = [wall(cen, lab, c[0], c[1], h)[0] for c in cols if len(c) == 2]
    pairs = [p for c in cols for p in c]
    nW4 = [wall(cen, lab, [p[0]], [p[1]], h)[0] if len(p) == 2 else None for p in pairs]
    # skin and outward normals
    dd, nn = cKDTree(cen).query(cen, k=8); dmin = np.full(len(cen), np.inf)
    for col in range(1, 8):
        diff = lab[nn[:, col]] != lab; upd = diff & (dd[:, col] < dmin); dmin[upd] = dd[upd, col]
    skin = dmin > 0.5 * h
    sc, sn, sa = cen[skin], nrm[skin].copy(), area[skin]
    flip = np.einsum("ij,ij->i", sn, sc - O) < 0; sn[flip] = -sn[flip]
    w4m = unit(np.sum([v * np.sign(np.dot(v, nW4[0])) for v in nW4 if v is not None], axis=0))
    caps = {}
    for key, n in (("W2", nW2), ("W3", unit(nW3[0])), ("W4", w4m)):
        for sgn in (1, -1):
            sel = (sn @ (sgn * n)) > np.cos(np.radians(30))
            if sel.sum() < 30:
                caps[(key, sgn)] = (np.inf, 0); continue
            X = sc[sel] - sc[sel].mean(0); ev, V = np.linalg.eigh(X.T @ X)
            resid = float(np.sqrt(ev[0] / sel.sum())); radius = float(np.sqrt((ev[1] + ev[2]) / sel.sum()))
            caps[(key, sgn)] = (resid / radius, float(sa[sel].sum()))
    flat_key = min(caps, key=lambda k: caps[k][0])
    axis = {"W2": nW2, "W3": unit(nW3[0]), "W4": w4m}[flat_key[0]] * flat_key[1]
    row = dict(embryo=name, tree=str(tm), halves=str(halves), pairs=str(pairs),
               W4_vs_axis=round(acute(w4m, axis), 1),
               W2_vs_axis=round(acute(nW2, axis), 1),
               W3_vs_axis=";".join(f"{acute(v, axis):.1f}" for v in nW3),
               W2_vs_W3=";".join(f"{acute(nW2, v):.1f}" for v in nW3),
               W4_parallel_max=round(max(acute(a, b) for i, a in enumerate(nW4) for b in nW4[i + 1:] if a is not None and b is not None), 1),
               flattest_cap=f"{flat_key[0]}{'+' if flat_key[1] > 0 else '-'}",
               cap_flatness=";".join(f"{k[0]}{'+' if k[1] > 0 else '-'}:{v[0]:.3f}" for k, v in sorted(caps.items())))
    return row, axis, pairs, lab


def render(name, m, pairs, axis, path):
    lab = np.asarray(m.cell_data["Label"], int)
    col = np.zeros(len(lab)); pal = {c: i for i, p in enumerate(pairs) for c in p}
    shade = {c: (pal[c] * 2 + (0 if c == p[0] else 1)) for p in pairs for c in p}
    m = m.copy(); m.cell_data["pair"] = np.array([shade.get(l, -1) for l in lab], float)
    pl = pv.Plotter(off_screen=True, shape=(1, 2), window_size=(1000, 480))
    c = m.center; side = np.cross(axis, [1, 0, 0] if abs(axis[0]) < 0.9 else [0, 1, 0])
    for k, (pos, up, title) in enumerate([(c + unit(side) * 200, axis, "side (axis up = flattest cap)"),
                                           (c + axis * 200, unit(side), "view from flattest cap")]):
        pl.subplot(0, k); pl.add_mesh(m, scalars="pair", cmap="tab20", clim=(0, 19), show_edges=False, show_scalar_bar=False)
        pl.camera_position = [tuple(pos), tuple(c), tuple(up)]; pl.add_text(f"{name}  {title}", font_size=9)
    pl.screenshot(path); pl.close()


rows = []
for name in NAMES:
    mp = os.path.join(MESH_DIR, name + ".vtu")
    res = build_tree_bidirectional(mp)
    tm = {int(k): tuple(int(x) for x in v) for k, v in res["tree_map"].items()}
    m = pv.read(mp)
    row, axis, pairs, lab = analyse(name, tm, m)
    row["build_status"] = res.get("status", "")[:80]
    rows.append(row)
    render(name, m, pairs, axis, os.path.join(OUT, f"qc_{name}.png"))
    json.dump(dict(embryo=name, mesh=mp, tree_map={str(k): v for k, v in tm.items()}), open(os.path.join(OUT, f"tree_{name}.json"), "w"))
df = pd.DataFrame(rows); df.to_csv(os.path.join(OUT, "tree_checks.csv"), index=False)
pd.set_option("display.width", 260); pd.set_option("display.max_colwidth", 60)
print(df[["embryo", "pairs", "W4_vs_axis", "W2_vs_axis", "W3_vs_axis", "W2_vs_W3", "W4_parallel_max", "flattest_cap"]].to_string(index=False))
print(df[["embryo", "cap_flatness"]].to_string(index=False))
