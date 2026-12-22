"""Ideal teardrop (axisymmetric, r(u)=sqrt(1-u^2)(1+tau u), max radius 1, half-length = aspect).
Three conditions: equal volume (EV), through the centroid (C), minimum area (MA).
For each pair, find the best plane. Plane: normal n = (sin t, 0, cos t) (t = tilt from transverse), offset d along n from the centroid."""
import numpy as np
from teardrop_model import profile_fn, centroid_z
def setup(aspect, tau, ng=140):
    z, r = profile_fn(aspect, tau); zc = centroid_z(z, r)
    g = np.linspace(-1.05, 1.05, ng); gz = np.linspace(z[0], z[-1], int(ng*aspect))
    X, Y, Z = np.meshgrid(g, g, gz, indexing="ij")
    inside = X**2 + Y**2 <= np.interp(Z, z, r, left=0, right=0)**2
    P = np.c_[X[inside], Y[inside], Z[inside] - zc]          # voxel centres, centroid at origin
    return z, r, zc, P
def area(z, r, zc, t, d, ns=6001):
    s = np.linspace(-4, 4, ns); x = d*np.sin(t) + s*np.cos(t); zz = zc + d*np.cos(t) - s*np.sin(t)
    rz = np.interp(zz, z, r, left=0, right=0); return np.trapezoid(2*np.sqrt(np.clip(rz**2 - x**2, 0, None)), s)
def analyse(aspect, tau):
    z, r, zc, P = setup(aspect, tau); ts = np.deg2rad(np.arange(0, 91, 1)); out = {}
    A0 = area(z, r, zc, 0, 0)                                  # transverse through centroid
    rows = []
    for t in ts:
        proj = P[:, 0]*np.sin(t) + P[:, 2]*np.cos(t)
        d_ev = np.median(proj)                                   # offset that halves the volume
        f_c = np.mean(proj < 0)                                  # volume fraction cut off by the plane through the centroid
        rows.append((np.degrees(t), d_ev, area(z, r, zc, t, d_ev)/A0, area(z, r, zc, t, 0)/A0, f_c))
    R = np.array(rows)
    i = np.argmin(R[:, 2]); out["EV+MA"] = dict(tilt=R[i, 0], offset_from_centroid=R[i, 1], area=R[i, 2])
    j = np.argmin(R[:, 3]); out["C+MA"] = dict(tilt=R[j, 0], volume_fraction=R[j, 4], area=R[j, 3])
    ok = np.where(np.abs(R[:, 4] - 0.5) < 0.005)[0]
    out["EV+C"] = dict(tilts=(R[ok, 0].min(), R[ok, 0].max()) if len(ok) else None, area=R[ok, 3].min() if len(ok) else None)
    # also: volume fraction of the transverse centroid plane and offset of transverse EV plane
    out["transverse"] = dict(fraction_at_centroid=R[0, 4], ev_offset=R[0, 1])
    return out, R
if __name__ == "__main__":
    np.set_printoptions(suppress=True)
    for asp, tau in [(1.37, 0.17), (1.37, 0.40), (2.2, 0.17), (1.0, 0.4)]:
        o, R = analyse(asp, tau); print(f"\naspect {asp}, taper {tau}")
        for k, v in o.items(): print("  ", k, {a: (np.round(b, 3) if b is not None else None) for a, b in v.items()})
        print("   volume fraction of centroid planes at tilt 0/30/60/80/90:", np.round(R[[0, 30, 60, 80, 90], 4], 3))
