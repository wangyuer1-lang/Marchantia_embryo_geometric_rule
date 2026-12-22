"""Where is the transverse plane through the centroid relative to (i) the equal-volume transverse plane and
(ii) the widest section? Offsets normalized by the radius of the equal-volume sphere, as in Fig. 4c."""
import sys, os, csv, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
FIG2=r"<local>/fig2_endcap_radius_paired"
sys.path.insert(0, FIG2); os.chdir(FIG2)
import compute_endcap_radius as M
from teardrop_model import profile_fn
os.chdir(HERE)
def stats(z, r):
    a = np.pi*r**2; V = np.cumsum((a[1:]+a[:-1])/2*np.diff(z)); V = np.r_[0, V]; Vt = V[-1]
    zc = np.trapezoid(a*z, z)/Vt; zh = np.interp(Vt/2, V, z); zmax = z[np.argmax(r)]
    Req = (3*Vt/(4*np.pi))**(1/3)
    Ac = np.interp(zc, z, a); Ah = np.interp(zh, z, a)
    # smallest transverse section among planes that cut off >= 25% volume on each side (to avoid tips)
    m = (V >= 0.25*Vt) & (V <= 0.75*Vt); Amin = a[m].min(); zmin = z[m][np.argmin(a[m])]
    return dict(off_half=(zc-zh)/Req, off_max=(zc-zmax)/Req, Ah_over_Ac=Ah/Ac, dlogA_dz=np.interp(zc, z, np.gradient(np.log(a+1e-12), z))*Req)
print('model (aspect, taper):')
for asp,tau in [(1.37,0.0),(1.37,0.17),(1.37,0.4),(2.0,0.4)]:
    z,r=profile_fn(asp,tau); s=stats(z,r); print(asp,tau,{k:round(v,4) for k,v in s.items()})
sys.path.insert(0, HERE)
from real_embryos import embryo_profile
names=[r['embryo'].replace('_aligned','') for r in csv.DictReader(open(os.path.join(FIG2,M.REF_CSV))) if r['stage']=='2cell']
S=[stats(*embryo_profile(M.read_vertices(M.find_mesh(n)))) for n in names]
for k in S[0]:
    v=np.array([s[k] for s in S]); print('real 2-cell',k,'median',round(float(np.median(v)),4),'IQR',np.percentile(v,[25,75]).round(4),'range',round(float(v.min()),4),round(float(v.max()),4))
