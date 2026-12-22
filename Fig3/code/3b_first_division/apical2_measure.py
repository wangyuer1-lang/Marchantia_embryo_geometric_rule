from pathlib import Path
import json, csv
import numpy as np, tifffile as tf, yaml
from scipy.ndimage import binary_erosion
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root=Path(r'<local>/01_specimens')
work=Path(__file__).parent/'violin-comparison'
work.mkdir(exist_ok=True)
manual_exclusions=json.loads((work/'manual_exclusions.json').read_text(encoding='utf8')) if (work/'manual_exclusions.json').exists() else {}
rng=np.random.default_rng(106)
rows=[]
fig,axs=plt.subplots(4,4,figsize=(12,12),subplot_kw={'projection':'3d'})
for ax,p in zip(axs.flat,sorted(root.glob('At_Embryo_2cell_*'))):
    lf=next((p/'processed/labels').glob('02c*labels.tif'))
    a=tf.imread(lf); mask=a>0
    meta=yaml.safe_load((p/'metadata.yaml').read_text(encoding='utf8'))
    scale=np.array(meta['segmentation']['voxel_size_xyz'])
    labels=np.unique(a)[1:]
    wall=[]; weights=[]
    for dim in range(3):
        s1=[slice(None)]*3;s2=s1.copy();s1[dim]=slice(None,-1);s2[dim]=slice(1,None)
        v1,v2=a[tuple(s1)],a[tuple(s2)]
        q=((v1==labels[0])&(v2==labels[1]))|((v1==labels[1])&(v2==labels[0]))
        xyz=np.argwhere(q).astype(float);xyz[:,dim]+=.5
        wall.append(xyz[:,::-1]*scale)
        weights.append(np.full(len(xyz),np.prod(scale)/scale[2-dim]))
    wall=np.concatenate(wall)
    weights=np.concatenate(weights)
    if len(wall)<30: raise ValueError((p.name,'too few interface samples',len(wall)))
    wcenter=np.average(wall,axis=0,weights=weights)
    _,_,vt=np.linalg.svd((wall-wcenter)*np.sqrt(weights[:,None]),full_matrices=False); nw=vt[-1]
    # In all 16 raw stacks the suspensor is on the +image-Y side (visually checked).
    # Basal boundary of the embryo proper, independently selected without using nw.
    valid=mask.any(axis=1)
    zz,xx=np.where(valid)
    yy=mask.shape[1]-1-np.argmax(mask[:,::-1,:],axis=1)[valid]
    bp=np.column_stack([xx,yy,zz])*scale
    center=np.median(bp[:,[0,2]],axis=0)
    extent=(np.max(bp[:,[0,2]],axis=0)-np.min(bp[:,[0,2]],axis=0))/2
    rad=((bp[:,[0,2]]-center)/extent)**2
    # Exclude peripheral shoulders. Radius 0.65 leaves the central basal cap.
    candidate=bp[rad.sum(1)<.65**2]
    X=np.column_stack([candidate[:,0],candidate[:,2],np.ones(len(candidate))])
    best=None
    tol=.6
    for k in range(1500):
        ids=rng.choice(len(candidate),3,replace=False)
        try:coef=np.linalg.solve(X[ids],candidate[ids,1])
        except np.linalg.LinAlgError:continue
        if np.linalg.norm(coef[:2])>1.5:continue
        resid=np.abs(X@coef-candidate[:,1])/np.sqrt(1+np.sum(coef[:2]**2))
        inside=resid<tol
        score=(inside.sum(),-np.median(resid))
        if best is None or score>best[0]:best=(score,inside)
    pts=candidate[best[1]]
    _,_,vt=np.linalg.svd(pts-pts.mean(0),full_matrices=False); nb=vt[-1]
    angle=float(np.degrees(np.arccos(np.clip(abs(nw@nb),0,1))))
    residual=np.abs((pts-pts.mean(0))@nb)
    # Sensitivity to central-cap definition, with robust median trimming.
    alt=[]
    for radius in [.5,.6,.7,.8]:
        ps=bp[rad.sum(1)<radius**2]
        for _ in range(3):
            _,_,v=np.linalg.svd(ps-ps.mean(0),full_matrices=False);n=v[-1]
            err=np.abs((ps-ps.mean(0))@n); ps=ps[err<=max(.6,float(np.quantile(err,.85)))]
        _,_,v=np.linalg.svd(ps-ps.mean(0),full_matrices=False)
        alt.append(float(np.degrees(np.arccos(np.clip(abs(nw@v[-1]),0,1)))))
    _,_,vt=np.linalg.svd((wall-wcenter)*np.sqrt(weights[:,None]),full_matrices=False)
    alt=[]
    for radius in [.5,.6,.7,.8]:
        ps=bp[rad.sum(1)<radius**2]
        for _ in range(3):
            _,_,v=np.linalg.svd(ps-ps.mean(0),full_matrices=False);n=v[-1]
            err=np.abs((ps-ps.mean(0))@n); ps=ps[err<=max(.6,float(np.quantile(err,.85)))]
        _,_,v=np.linalg.svd(ps-ps.mean(0),full_matrices=False)
        alt.append(float(np.degrees(np.arccos(np.clip(abs(nw@v[-1]),0,1)))))
    reasons=[]
    if mask[:,-1,:].any():reasons.append('basal-side crop contact')
    if max(alt)-min(alt)>3 or len(pts)/len(candidate)<.9:reasons.append('basal reference sensitive to cap extent')
    if p.name in manual_exclusions:reasons.append(manual_exclusions[p.name]['reason'])
    rows.append(dict(sample=p.name,included=not reasons,exclusion='; '.join(reasons),angle_deg=angle,wall_points=len(wall),cap_points=len(pts),cap_fraction=len(pts)/len(candidate),cap_rms_um=float(np.sqrt(np.mean(residual**2))),sensitivity_min=min(alt),sensitivity_max=max(alt),source=str(lf)))
    np.savez(work/(p.name+'_plane_fit.npz'),nw=nw,nb=nb,cw=wcenter,cb=pts.mean(0),scale=scale)
    surf=np.argwhere(mask&~binary_erosion(mask))[::5,::-1]*scale
    ax.scatter(*surf.T,s=1,c='#cccccc',alpha=.2)
    ax.scatter(*wall[::3].T,s=2,c='#009e73',alpha=.5)
    ax.scatter(*pts[::3].T,s=3,c='#cc3344',alpha=.8)
    ax.set_box_aspect(np.ptp(surf,axis=0));ax.view_init(elev=15,azim=-75)
    ax.set_title(p.name.removeprefix('At_Embryo_2cell_')+f' {angle:.1f}°\ncap RMS {np.sqrt(np.mean(residual**2)):.2f} µm',fontsize=9)
    ax.set_axis_off()
fig.tight_layout();fig.savefig(work/'apical2_plane_qc.png',dpi=160)
with (work/'apical2_preliminary_angles.csv').open('w',encoding='utf8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(json.dumps(rows,indent=2))
