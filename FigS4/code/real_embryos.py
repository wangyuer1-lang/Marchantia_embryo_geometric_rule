"""Radius profiles of real 2-cell embryos along the long axis (longest chord), fitted to the
teardrop family and used directly to compute section area vs tilt through the centroid."""
import sys, csv, numpy as np
sys.path.insert(0, r"<local>/fig2_endcap_radius_paired")
import os
os.chdir(r"<local>/fig2_endcap_radius_paired")
import compute_endcap_radius as M
from teardrop_model import profile_fn, area_curve
from scipy.optimize import least_squares
OUT = r"<local>/figS2_teardrop_section_area"
NB = 40

def embryo_profile(pts):
    axis, _, _ = M.long_axis(pts)
    c = pts.mean(0); X = pts - c
    t = X @ axis; perp = np.linalg.norm(X - np.outer(t, axis), axis=1)
    edges = np.linspace(t.min(), t.max(), NB + 1); mid = (edges[:-1] + edges[1:]) / 2
    r = np.array([np.percentile(perp[(t >= a) & (t <= b)], 95) if ((t >= a) & (t <= b)).sum() > 10 else np.nan
                  for a, b in zip(edges[:-1], edges[1:])])
    ok = ~np.isnan(r); mid, r = mid[ok], r[ok]
    z = np.concatenate([[t.min()], mid, [t.max()]]); r = np.concatenate([[0], r, [0]])
    # orient: blunt (hypobasal, larger end-cap) at +z, as in the model (tau>0 widens +z)
    if r[: len(r)//2].mean() > r[len(r)//2:].mean(): z, r = -z[::-1], r[::-1]
    z = z - (z[0] + z[-1]) / 2
    s = r.max(); return z / s, r / s

def fit(z, r):
    L = z[-1]; u = z / L
    def res(p):
        tau = p[0]; m = np.sqrt(np.clip(1 - u**2, 0, None)) * (1 + tau*u)
        uu = np.linspace(-1, 1, 2001); mm = np.sqrt(1-uu**2)*(1+tau*uu)
        return m / mm.max() - r
    p = least_squares(res, [0.2], bounds=([0], [0.9])).x
    return L, p[0]

rows = [r['embryo'].replace('_aligned', '') for r in csv.DictReader(open(M.REF_CSV)) if r['stage'] == '2cell']
th = np.deg2rad(np.arange(0, 91, 1))
out = []; curves = []
for nm in rows:
    pts = M.read_vertices(M.find_mesh(nm))
    z, r = embryo_profile(pts)
    a = area_curve(z, r, th); a = a / a[0]
    L, tau = fit(z, r)
    out.append(dict(embryo=nm, aspect=round(L, 4), taper=round(tau, 4),
                    A90_over_A0=round(a[-1], 4), A30_over_A0=round(a[30], 4),
                    theta_min_deg=int(np.argmin(a)), max_angle_within_5pct=int(np.where(a <= 1.05)[0].max())))
    curves.append(a)
with open(os.path.join(OUT, 'real_2cell_profiles.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
np.save(os.path.join(OUT, 'real_2cell_area_curves.npy'), np.array(curves))
import statistics as st
for k in ('aspect', 'taper', 'A90_over_A0', 'A30_over_A0', 'max_angle_within_5pct', 'theta_min_deg'):
    v = [o[k] for o in out]; print(k, 'median', st.median(v), 'range', min(v), max(v))
