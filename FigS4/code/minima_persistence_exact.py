"""Count local minima of the centroid-plane area landscape on the projective sphere (n ~ -n) with persistence.
Uses the (theta, phi) maps from landscape3d.py; theta=0 points merged into one; neighbours = k nearest directions by |n.m|."""
import numpy as np, csv
TH = np.deg2rad(np.arange(0, 91, 2)); PH = np.deg2rad(np.arange(0, 180, 2)); K = 8
maps = np.load('landscape_exact_maps.npy', allow_pickle=True).item()
dirs = []; idx = []
for i, t in enumerate(TH):
    for j, p in enumerate(PH):
        if i == 0 and j > 0: continue
        dirs.append([np.sin(t)*np.cos(p), np.sin(t)*np.sin(p), np.cos(t)]); idx.append((i, j))
D = np.array(dirs); G = np.abs(D @ D.T); np.fill_diagonal(G, -1)
NB = np.argsort(-G, axis=1)[:, :K]
def persistence(vals):
    order = np.argsort(vals); parent = {}; birth = {}; pers = []
    def find(a):
        while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for v in order:
        parent[v] = v; birth[v] = vals[v]
        roots = {find(u) for u in NB[v] if u in parent} | {find(u) for u in np.where(NB == v)[0] if u in parent and u != v}
        roots.discard(v)
        if not roots: continue
        roots = sorted(roots, key=lambda r: birth[r]); keep = roots[0]
        for r in roots[1:]: pers.append((birth[r], vals[v] - birth[r])); parent[r] = keep
        parent[v] = keep
    return pers, birth[find(order[0])]
rows = []
for n, A in maps.items():
    vals = np.array([A[i, j] for i, j in idx])
    vals = np.array([np.mean(np.r_[vals[k], vals[NB[k]]]) for k in range(len(vals))])   # light smoothing
    pers, gmin = persistence(vals)
    sig = [p for p in pers if p[1] > 0.01 * gmin]
    rows.append(dict(embryo=n, n_minima_persistence_gt_1pct=1 + len(sig), max_secondary_persistence_pct=round(100*max([p[1] for p in pers] or [0])/gmin, 2),
                     secondary=';'.join(f'{b:.3f}/{q*100:.1f}%' for b, q in sig)))
with open('landscape_exact_minima.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
v = [r['n_minima_persistence_gt_1pct'] for r in rows]
print('minima count (persistence > 1% of min area):', dict(zip(*np.unique(v, return_counts=True))))
print('largest secondary persistence (% of min area): median', np.median([r['max_secondary_persistence_pct'] for r in rows]), 'max', max(r['max_secondary_persistence_pct'] for r in rows))
for r in rows:
    if r['n_minima_persistence_gt_1pct'] > 1: print(r)
