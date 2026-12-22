"""Transverse section area along the body axis for real 2-cell embryos; positions of the centroid plane and
the equal-volume transverse plane. Axis runs from the tapered end (0) to the rounded end (1)."""
import sys, os, csv, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
FIG2 = r"<local>/fig2_endcap_radius_paired"
sys.path.insert(0, FIG2); os.chdir(FIG2)
import compute_endcap_radius as M
os.chdir(HERE)
NB = 40
def embryo_profile(pts):   # same as real_embryos.embryo_profile, copied to avoid re-running that script
    axis, _, _ = M.long_axis(pts); c = pts.mean(0); X = pts - c
    t = X @ axis; perp = np.linalg.norm(X - np.outer(t, axis), axis=1)
    e = np.linspace(t.min(), t.max(), NB + 1); mid = (e[:-1] + e[1:]) / 2
    r = np.array([np.percentile(perp[(t >= a) & (t <= b)], 95) if ((t >= a) & (t <= b)).sum() > 10 else np.nan for a, b in zip(e[:-1], e[1:])])
    ok = ~np.isnan(r); mid, r = mid[ok], r[ok]
    z = np.concatenate([[t.min()], mid, [t.max()]]); r = np.concatenate([[0], r, [0]])
    if r[: len(r)//2].mean() > r[len(r)//2:].mean(): z, r = -z[::-1], r[::-1]
    return z, r
names = [r['embryo'].replace('_aligned', '') for r in csv.DictReader(open(os.path.join(FIG2, M.REF_CSV))) if r['stage'] == '2cell']
U = np.linspace(0, 1, 101); prof = []; out = []
for n in names:
    z, r = embryo_profile(M.read_vertices(M.find_mesh(n)))
    a = np.pi * r**2; V = np.r_[0, np.cumsum((a[1:] + a[:-1]) / 2 * np.diff(z))]; Vt = V[-1]
    zc = np.trapezoid(a * z, z) / Vt; zh = np.interp(Vt / 2, V, z)
    L = z[-1] - z[0]; u = (z - z[0]) / L; uc = (zc - z[0]) / L; uh = (zh - z[0]) / L
    Ac = np.interp(zc, z, a); prof.append(np.interp(U, u, a) / Ac)
    out.append(dict(embryo=n, u_centroid=round(uc, 4), u_equal_volume=round(uh, 4), u_widest=round(float(u[np.argmax(r)]), 4),
                    A_equal_volume_over_A_centroid=round(float(np.interp(zh, z, a) / Ac), 4), A_max_over_A_centroid=round(float(a.max() / Ac), 4)))
np.save('axial_area_profiles.npy', np.array(prof))
with open('axial_planes_2cell.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
for k in list(out[0])[1:]:
    v = np.array([o[k] for o in out]); print(k, 'median', round(float(np.median(v)), 4), 'IQR', np.percentile(v, [25, 75]).round(4))
