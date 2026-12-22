"""Tier of every cell from the label image (suspensor = +y in all 8 raw stacks, checked by eye on zoom_*.png), W4 sister
pairs from shared wall area, and comparison with the bidirectional trees (tree_<name>.json). Read-only."""
import os, glob, json
import numpy as np, pandas as pd, tifffile, pyvista as pv
from scipy import ndimage as ndi

SPEC = r"<local>/01_specimens"
VAL = r"<local>/8 cell"
OUT = os.path.dirname(os.path.abspath(__file__))
MAP = {"08c_Col0_598": "Col0_598", "08c_Col0_609": "Col0_609", "08c_Col0_656": "Col0_656", "8c_Col_005": "Col_005",
       "8c_Col_008": "Col_008", "8c_Col_014": "Col_014", "08c_Col_122": "Col_122", "08c_Col_144": "Col_144"}


def leaves(tm, n):
    return [n] if n not in tm else leaves(tm, tm[n][0]) + leaves(tm, tm[n][1])


rows, sol = [], {}
for name, short in MAP.items():
    d = os.path.join(SPEC, "At_Embryo_8cell_" + short)
    lab = np.asarray(tifffile.imread(glob.glob(os.path.join(d, "processed", "labels", "*_labels.tif"))[0]))
    cells = [c for c in np.unique(lab) if c > 0]
    cy = {c: float(np.mean(np.nonzero(lab == c)[1])) for c in cells}           # image y (suspensor = +y)
    order = sorted(cells, key=lambda c: cy[c]); upper, lower = order[:4], order[4:]
    gap = (cy[order[4]] - cy[order[3]]) / (np.std(list(cy.values())) + 1e-9)
    # shared wall area between labels (6-neighbour voxel faces)
    contact = {}
    for ax in range(3):
        a = np.moveaxis(lab, ax, 0); p, q = a[:-1].ravel(), a[1:].ravel(); m = (p != q) & (p > 0) & (q > 0)
        for x, y in zip(p[m], q[m]):
            k = (min(x, y), max(x, y)); contact[k] = contact.get(k, 0) + 1
    ct = lambda a, b: contact.get((min(a, b), max(a, b)), 0)
    sis = {u: max(lower, key=lambda l: ct(u, l)) for u in upper}
    one_to_one = len(set(sis.values())) == 4
    pairs_true = sorted(tuple(sorted((u, sis[u]))) for u in upper)
    # mesh labels in the project's mesh match the label image?  (cell volumes)
    m = pv.read(os.path.join(VAL, name + ".vtu")); ml = np.asarray(m.cell_data["Label"], int)
    tm = {int(k): tuple(v) for k, v in json.load(open(os.path.join(OUT, f"tree_{name}.json")))["tree_map"].items()}
    kids = {c for v in tm.values() for c in v}; root = [k for k in tm if k not in kids][0]
    leafpairs = sorted(tuple(sorted(tm[n])) for n in tm if all(c not in tm for c in tm[n]))
    vox = {c: int((lab == c).sum()) for c in cells}
    rows.append(dict(embryo=name, upper=upper, lower=lower, tier_gap_sd=round(gap, 2), sisters_one_to_one=one_to_one,
                     true_W4_pairs=pairs_true, tree_leaf_pairs=leafpairs, tree_correct_W4=leafpairs == pairs_true,
                     mesh_labels_match=sorted(set(ml)) == sorted(cells)))
    sol[name] = dict(upper=[int(x) for x in upper], lower=[int(x) for x in lower], pairs=[[int(a), int(b)] for a, b in pairs_true])
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 50)
df = pd.DataFrame(rows); print(df.to_string(index=False)); df.to_csv(os.path.join(OUT, "tier_check.csv"), index=False)
json.dump(sol, open(os.path.join(OUT, "true_W4_pairs.json"), "w"), indent=1)
