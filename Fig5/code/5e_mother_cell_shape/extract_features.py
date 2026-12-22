from pathlib import Path
import importlib.util, json, hashlib, sys, platform
import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull

HERE=Path(__file__).parent
BASE=Path('<local>/PCA_AXIS_COMPARISON')
MP=BASE/'division_plane_vs_epidermis_16cell'
spec=importlib.util.spec_from_file_location('original_measure',MP/'02_measure_angles.py')
meas=importlib.util.module_from_spec(spec);spec.loader.exec_module(meas)
df=pd.read_csv(BASE/'division_plane_vs_epidermis_16cell_At/species_comparison_events.csv')
df=df[(df.species=='Marchantia')&df.angle_sealed_deg.notna()].copy()
assert len(df)==79 and df.specimen.nunique()==10

def volume_moments(emb,labels):
    origin=emb.points[emb.group_point_idx(labels)].mean(0)
    idx=np.isin(emb.lab,labels)
    v=emb.points[emb.tri[idx]]-origin
    sg=np.array([emb.sign[int(l)] for l in emb.lab[idx]])
    w=np.einsum('ij,ij->i',v[:,0],np.cross(v[:,1],v[:,2]))*sg/6
    V=w.sum();s=v.sum(1)
    c=(w[:,None]*s/4).sum(0)/V
    mom=((np.einsum('nki,nkj->nij',v,v)+np.einsum('ni,nj->nij',s,s))*w[:,None,None]/20).sum(0)/V
    cov=mom-np.outer(c,c)
    ev,U=np.linalg.eigh(cov)
    assert V>0 and ev.min()>0
    return V,c+origin,ev,U

def cross_section(hpts,simplices,axis,origin,levels):
    # Convex-envelope sections: edges intersected with planes, then planar hull.
    edges=np.unique(np.sort(np.concatenate([simplices[:,[0,1]],simplices[:,[0,2]],simplices[:,[1,2]]]),axis=1),axis=0)
    aa,bb=hpts[edges[:,0]],hpts[edges[:,1]]
    za=(aa-origin)@axis;zb=(bb-origin)@axis
    seed=np.eye(3)[np.argmin(np.abs(axis))]
    u=meas.unit(np.cross(axis,seed));v=np.cross(axis,u)
    areas=[]
    for z in levels:
        mask=((za<z)&(zb>z))|((za>z)&(zb<z))
        f=(z-za[mask])/(zb[mask]-za[mask])
        pts=aa[mask]+f[:,None]*(bb[mask]-aa[mask])
        uv=np.c_[(pts-origin)@u,(pts-origin)@v]
        if len(uv)<3: areas.append(0.);continue
        areas.append(ConvexHull(uv).volume)
    return np.array(areas)

def actual_sections(triangles,out_sign,axis,origin,levels):
    # Directed contour integration of each closed daughter surface. Internal
    # sister interfaces cancel, preserving real concavities rather than filling
    # them with a hull. Sum of daughter section areas reconstructs the mother.
    triangles=triangles-origin
    z=triangles@axis
    normal=np.cross(triangles[:,1]-triangles[:,0],triangles[:,2]-triangles[:,0])*out_sign[:,None]
    tangent=np.cross(axis,normal)
    answer=[]
    for level in levels:
        crossing=(z.min(1)<level)&(z.max(1)>level)
        t,zz,tt=triangles[crossing],z[crossing],tangent[crossing]
        endpoints=np.full((len(t),3,3),np.nan)
        for k,(a,b) in enumerate([(0,1),(1,2),(2,0)]):
            hit=((zz[:,a]<=level)&(zz[:,b]>level))|((zz[:,b]<=level)&(zz[:,a]>level))
            frac=(level-zz[hit,a])/(zz[hit,b]-zz[hit,a])
            endpoints[hit,k]=t[hit,a]+frac[:,None]*(t[hit,b]-t[hit,a])
        valid=np.isfinite(endpoints[:,:,0]);assert np.all(valid.sum(1)==2)
        ends=endpoints[valid].reshape(-1,2,3)
        a,b=ends[:,0],ends[:,1]
        orientation=np.sign(np.einsum('ij,ij->i',b-a,tt))
        area=.5*np.sum((np.cross(a,b)@axis)*orientation)
        answer.append(float(area))
    return np.array(answer)

def check_sections():
    for shape in ['cube','pyramid']:
        pts=np.array(list(__import__('itertools').product([-1.,1.],repeat=3))) if shape=='cube' else np.array([[-1,-1,0],[-1,1,0],[1,-1,0],[1,1,0],[0,0,2.]])
        hull=ConvexHull(pts);tri=pts[hull.simplices]
        sg=np.sign(np.einsum('ij,ij->i',np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),tri.mean(1)-pts.mean(0)))
        levels=np.array([.17,.39,.73])
        a=actual_sections(tri,sg,np.array([0.,0.,1.]),np.zeros(3),levels)
        expected=np.full(3,4.) if shape=='cube' else 4*(1-levels/2)**2
        assert np.allclose(a,expected,atol=1e-10),(shape,a,expected)
    print('Exact section integration passed analytic cube and pyramid tests.',flush=True)

check_sections()

rows=[];provenance=[];profiles=[];qc=[]
for name,g in df.groupby('specimen',sort=True):
    rec=json.loads((MP/'lineage'/f'{name}.json').read_text())
    mesh=Path(rec['mesh'])
    emb=meas.Embryo(mesh,exclude=rec['excluded_labels'])
    provenance.append({'specimen':name,'mesh':str(mesh),'sha256':hashlib.sha256(mesh.read_bytes()).hexdigest(),'excluded_labels':rec['excluded_labels'],'lineage':str(MP/'lineage'/f'{name}.json')})
    for _,row in g.iterrows():
        labels=[int(row.cells_a),int(row.cells_b)]
        allidx=np.isin(emb.lab,labels)
        ext=allidx&emb.exterior
        area=emb.area[ext];A=area.sum()
        cap=(area[:,None]*emb.cen[ext]).sum(0)/A
        vec=(area[:,None]*emb.out_nrm[ext]).sum(0)
        norm=meas.unit(vec);inward=-norm
        coherence=np.linalg.norm(vec)/A
        V,centroid,ev,U=volume_moments(emb,labels)
        R=(3*V/(4*np.pi))**(1/3)
        mother_boundary=allidx & ~np.isin(emb.partner,labels)
        Am=emb.area[mother_boundary].sum()
        pp=emb.points[emb.group_point_idx(labels)]
        pp=np.unique(np.round(pp,7),axis=0)
        hull=ConvexHull(pp)
        depth=(pp-cap)@inward
        dmin,dmax=depth.min(),depth.max();span=dmax-dmin
        frac=np.arange(.05,.951,.025)
        depths=dmin+frac*span
        cs_hull=cross_section(pp,hull.simplices,inward,cap,depths)
        cs=actual_sections(emb.points[emb.tri[allidx]],np.array([emb.sign[int(l)] for l in emb.lab[allidx]]),inward,cap,depths)
        assert cs.min()>0
        section=lambda f:float(np.interp(f,frac,cs))
        # Volume of the hull, not of the actual concave union, is used only in section QC.
        integrated=np.trapezoid(np.r_[0,cs,0],np.r_[dmin,depths,dmax])
        w=emb.wall_from_points([labels[0]],[labels[1]])
        wt=emb.wall_triangles([labels[0]],[labels[1]])
        local=emb.surface_normal(labels,wall=w['points'],radius=R)
        reproduced=meas.acute(w['normal'],local['normal'])
        ownwhole=meas.acute(w['normal'],norm)
        out=dict(row)
        out.update(event_id=f'{row.specimen_short}:{labels[0]}|{labels[1]}',
            outer_area_norm=A/V**(2/3),outer_normal_dispersion=1-coherence,
            inward_depth_R=dmax/R,taper_A85_A50=section(.85)/section(.50),
            radial_aspect=span/(2*np.sqrt(A/np.pi)),volume_PCA_elongation=np.sqrt(ev[-1]/ev[0]),
            outer_area=A,mother_volume=V,mother_surface_area=Am,outer_fraction=A/Am,
            depth_total_R=span/R,depth_raw=dmax,span_raw=span,
            taper_A80_A50=section(.80)/section(.50),taper_A90_A50=section(.90)/section(.50),
            effective_tip_angle_deg=2*np.degrees(np.arctan(np.sqrt(section(.85)/np.pi)/(.15*span))),
            PCA_longaxis_vs_surface_deg=meas.acute(U[:,-1],norm),
            hull_volume=hull.volume,hull_volume_ratio=hull.volume/V,
            section_volume_ratio=integrated/V,
            hull_taper_A85_A50=float(np.interp(.85,frac,cs_hull)/np.interp(.50,frac,cs_hull)),
            recomputed_angle_deg=reproduced,recomputed_whole_angle_deg=ownwhole,
            whole_surface_coherence=coherence,angle_reproduction_error=reproduced-float(row.angle_deg),
            volume_error_relative=(V-(row.volume_a+row.volume_b))/V,
            axis_inward=json.dumps(inward.tolist()),cap_centroid=json.dumps(cap.tolist()),
            mother_centroid=json.dumps(centroid.tolist()),h_pts=emb.h_pts,h_tri=emb.h_tri,
            cell_ids=json.dumps(labels),mesh_path=str(mesh))
        rows.append(out)
        for f,a,ah in zip(frac,cs,cs_hull):profiles.append(dict(event_id=out['event_id'],fraction=float(f),area_normalized=a/(np.pi*R*R),hull_area_normalized=ah/(np.pi*R*R)))
        np.savez_compressed(HERE/f"geometry_{row.specimen_short}_{int(row.node)}.npz",points=pp,tri=emb.points[emb.tri[mother_boundary]],exterior_tri=emb.points[emb.tri[ext]],wall_tri=emb.points[emb.tri[allidx & (emb.lab==labels[0]) & np.isin(emb.partner,[labels[1]])]],axis=inward,cap=cap,centroid=centroid,normal=w['normal'])
    pd.DataFrame(rows).to_csv(HERE/'features.csv',index=False,encoding='utf-8-sig')
    print(name,len(g),'events extracted',flush=True)
pd.DataFrame(profiles).to_csv(HERE/'profiles.csv',index=False)
(HERE/'provenance.json').write_text(json.dumps({'python':sys.executable,'python_version':platform.python_version(),'original_measure_script':str(MP/'02_measure_angles.py'),'original_angle_csv':str(BASE/'division_plane_vs_epidermis_16cell_At/species_comparison_events.csv'),'meshes':provenance},ensure_ascii=False,indent=2),encoding='utf8')
r=pd.DataFrame(rows)
print(r[['angle_reproduction_error','volume_error_relative','hull_volume_ratio','section_volume_ratio']].describe().to_string())
assert r.angle_reproduction_error.abs().max()<.006
assert r.volume_error_relative.abs().max()<.0001
assert r.section_volume_ratio.between(.975,1.015).all()
print('All 79 original angles reproduced to source rounding precision.',flush=True)
