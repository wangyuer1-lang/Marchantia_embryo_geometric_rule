"""Minimum-area basins on the full set of plane orientations (theta 0-90, phi 0-360, 3-degree grid; n ~ -n).
Persistence via union-find on a k-nearest-neighbour graph (|n.m|). A secondary minimum is a separate basin if its
persistence exceeds 2% of the minimum area and it lies > 30 degrees from the global minimum."""
import numpy as np, csv
TH = np.deg2rad(np.arange(0, 91, 3)); PH = np.deg2rad(np.arange(0, 360, 3)); K = 8
maps = np.load('landscape_full_maps.npy', allow_pickle=True).item()
idx = [(i, j) for i in range(len(TH)) for j in range(len(PH)) if not (i == 0 and j > 0)]
D = np.array([[np.sin(TH[i])*np.cos(PH[j]), np.sin(TH[i])*np.sin(PH[j]), np.cos(TH[i])] for i, j in idx])
G = np.abs(D @ D.T); np.fill_diagonal(G, -1); NB = np.argsort(-G, axis=1)[:, :K]
REV = [[] for _ in range(len(D))]
for a in range(len(D)):
    for b in NB[a]: REV[b].append(a)
def persistence(vals):
    order = np.argsort(vals); parent = {}; birth = {}; out = []
    def find(a):
        while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for v in order:
        parent[v] = v; birth[v] = vals[v]
        roots = {find(u) for u in list(NB[v]) + REV[v] if u in parent and u != v}
        if not roots: continue
        roots = sorted(roots, key=lambda r: birth[r]); keep = roots[0]
        for r in roots[1:]: out.append((r, birth[r], vals[v] - birth[r])); parent[r] = keep
        parent[v] = keep
    return out, order[0]
if __name__ == "__main__":
    rows = []
    for n, A in maps.items():
        vals = np.array([A[i, j] for i, j in idx]); out, g = persistence(vals)
        sep = [(np.degrees(np.arccos(min(1, abs(D[r] @ D[g])))), b, p) for r, b, p in out if p > 0.02 * vals[g]]
        far = [s for s in sep if s[0] > 30]
        rows.append(dict(embryo=n, global_min_tilt=round(float(np.degrees(TH[idx[g][0]])), 1), max_over_min=round(float(A.max()), 3),
                         n_basins=1 + len(far), separate_minima=';'.join(f'{a:.0f}deg/{b:.3f}/{p*100:.1f}%' for a, b, p in far),
                         n_ripples_within_30deg=len(sep) - len(far)))
    with open('basins_full.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    nb = [r['n_basins'] for r in rows]; print('basins:', dict(zip(*np.unique(nb, return_counts=True))))
    print('global min tilt median', np.median([r['global_min_tilt'] for r in rows]), 'max', max(r['global_min_tilt'] for r in rows), '| max/min median', np.median([r['max_over_min'] for r in rows]))
    for r in rows:
        if r['n_basins'] > 1: print(r)
