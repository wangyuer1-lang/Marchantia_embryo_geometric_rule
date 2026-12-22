"""
Fig. S2: why a blunt teardrop makes centroid-passing division planes nearly equal in area.

Axisymmetric shape, long axis z, u = z/L in [-1, 1]:
    r(u) = sqrt(1 - u^2) * (1 + tau*u)          (tau = taper: 0 ellipsoid/sphere, larger = more teardrop)
then rescaled so that max radius = 1 and half-length L = aspect * 1 (aspect = half-length / max radius).
For a plane through the centroid whose normal is tilted by theta from the long axis
(theta = 0: transverse section), the section area is computed exactly as a 1D integral:
    A(theta) = int 2*sqrt(max(0, r(z(s))^2 - (s cos theta)^2)) ds,  z(s) = z_c - s sin theta.
"""
import numpy as np

def profile_fn(aspect, tau, n=4001):
    u = np.linspace(-1, 1, n)
    r = np.sqrt(np.clip(1 - u**2, 0, None)) * (1 + tau * u)
    r = r / r.max()
    z = u * aspect
    return z, r

def centroid_z(z, r):
    w = r**2
    return np.trapezoid(w * z, z) / np.trapezoid(w, z)

def section_area(z, r, theta, zc=None, ns=4001):
    if zc is None: zc = centroid_z(z, r)
    L = max(abs(z[0]), abs(z[-1])) * 1.5
    s = np.linspace(-L - 2, L + 2, ns)
    zs = zc - s * np.sin(theta)
    rz = np.interp(zs, z, r, left=0.0, right=0.0)
    h = rz**2 - (s * np.cos(theta))**2
    return np.trapezoid(2 * np.sqrt(np.clip(h, 0, None)), s)

def area_curve(z, r, thetas):
    zc = centroid_z(z, r)
    return np.array([section_area(z, r, t, zc) for t in thetas])

if __name__ == "__main__":
    th = np.deg2rad(np.arange(0, 91, 1))
    # sanity: sphere -> flat, area = pi
    z, r = profile_fn(1.0, 0.0); a = area_curve(z, r, th)
    print("sphere A/pi min,max:", a.min()/np.pi, a.max()/np.pi)
    # prolate ellipsoid aspect 2: A(0)=pi, A(90)=2pi
    z, r = profile_fn(2.0, 0.0); a = area_curve(z, r, th)
    print("ellipsoid 2:1 A0/pi, A90/pi:", a[0]/np.pi, a[-1]/np.pi)
