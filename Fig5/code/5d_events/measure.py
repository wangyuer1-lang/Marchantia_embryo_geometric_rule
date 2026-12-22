from pathlib import Path
import json, hashlib
import numpy as np, pandas as pd, pyvista as pv, tifffile as tf
HERE=Path('<local>/fig5-inner-20261007');ROOT=HERE.parents[1]
OUT=ROOT/'outputs/Fig5_inner_outer_reanalysis_20261007';OUT.mkdir(exist_ok=True)
MP=ROOT/'outputs/marchantia_fourth_division_plane_check/events.csv'
AT=ROOT/'outputs/arabidopsis_tier_inner_outer_centroid_analysis/events.csv'
mp=pd.read_csv(MP);at=pd.read_csv(AT)
assert len(mp)==78 and (mp.generation==4).all() and len(at)==64
mp['group']=np.where(mp.n_inner_daughters>0,'MP_inner','MP_no')
at['group']='AT_'+at.tier.str.lower()
meta=json.loads((ROOT/'outputs/arabidopsis_tier_inner_outer_centroid_analysis/provenance.json').read_text(encoding='utf8'))
at_paths={m['specimen']:m['mesh'] for m in meta['meshes']}
at['mesh_path']=at.specimen.map(at_paths)
d=pd.concat([mp,at],ignore_index=True)
def volcent(tri):
    o=tri.reshape(-1,3).mean(0);t=tri-o
    weights=np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2]))/6
    v=weights.sum();c=(weights[:,None]*t.sum(1)/4).sum(0)/v+o
    return abs(v),c
def winding(tri,c):
    v=tri-c;a,b,c=v[:,0],v[:,1],v[:,2];la=np.linalg.norm(a,axis=1);lb=np.linalg.norm(b,axis=1);lc=np.linalg.norm(c,axis=1)
    num=np.einsum('ij,ij->i',a,np.cross(b,c))
    den=la*lb*lc+np.einsum('ij,ij->i',a,b)*lc+np.einsum('ij,ij->i',b,c)*la+np.einsum('ij,ij->i',c,a)*lb
    return abs(np.arctan2(num,den).sum()/(2*np.pi))
def nearest_exact(tri,p):
    # Independent continuous point-to-triangle calculation, including edges.
    a,b,c=tri[:,0],tri[:,1],tri[:,2];v0=b-a;v1=c-a;v2=p-a
    d00=(v0*v0).sum(1);d01=(v0*v1).sum(1);d11=(v1*v1).sum(1)
    d20=(v2*v0).sum(1);d21=(v2*v1).sum(1);den=d00*d11-d01*d01
    valid=den>1e-16;u=np.divide(d11*d20-d01*d21,den,out=np.full(len(den),-1.),where=valid)
    v=np.divide(d00*d21-d01*d20,den,out=np.full(len(den),-1.),where=valid)
    q=a+u[:,None]*v0+v[:,None]*v1;inside=valid&(u>=0)&(v>=0)&(u+v<=1)
    cand=[q[inside]]
    for s,t in [(a,b),(b,c),(c,a)]:
        edge=t-s;dd=(edge*edge).sum(1);frac=np.divide(((p-s)*edge).sum(1),dd,out=np.zeros(len(dd)),where=dd>0)
        cand.append(s+np.clip(frac,0,1)[:,None]*edge)
    cand=np.concatenate(cand);dist=np.linalg.norm(cand-p,axis=1);i=dist.argmin()
    return dist[i],cand[i]
def intersections(tri,c,u):
    e1=tri[:,1]-tri[:,0];e2=tri[:,2]-tri[:,0];p=np.cross(u,e2);det=np.einsum('ij,ij->i',e1,p)
    ok=abs(det)>1e-12;e1=e1[ok];e2=e2[ok];p=p[ok];det=det[ok];tri=tri[ok]
    t=c-tri[:,0];q=np.cross(t,e1);a=np.einsum('ij,ij->i',t,p)/det;b=(q@u)/det
    hit=(a>=-1e-9)&(b>=-1e-9)&(a+b<=1+1e-9);tt=np.einsum('ij,ij->i',e2,q)/det
    return tt[hit]
def wall_moments(t):
    area=np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1)/2
    A=area.sum();q=(t.mean(1)*area[:,None]).sum(0)/A;z=t-q;s=z.sum(1)
    cov=((np.einsum('nki,nkj->nij',z,z)+np.einsum('ni,nj->nij',s,s))*area[:,None,None]/12).sum(0)/A
    ev,U=np.linalg.eigh(cov);return A,q,max(0,ev[0])**.5,U[:,0]
rows=[];sources=[MP,AT];meshmeta=[];cal=[]
for specimen,g in d.groupby('specimen',sort=True):
    meshpath=Path(g.iloc[0].mesh_path);mesh=pv.read(str(meshpath))
    pts=np.asarray(mesh.points,float);idx=np.asarray(mesh.cell_connectivity).reshape(-1,3);labs=np.asarray(mesh.cell_data['Label'],int)
    tris=pts[idx];cell={int(l):volcent(tris[labs==l]) for l in set(g.cells_a.astype(int))|set(g.cells_b.astype(int))}
    for _,r in g.iterrows():
        a,b=int(r.cells_a),int(r.cells_b);va,ca=cell[a];vb,cb=cell[b]
        c=(va*ca+vb*cb)/(va+vb);R=(3*(va+vb)/(4*np.pi))**(1/3)
        geo=(ROOT/'work/marchantia-shape-angle'/f'geometry_{r.specimen_short}_{int(r.node)}.npz') if r.species=='Marchantia' else (AT.parent/'geometry'/f'geometry_{r.specimen_short}_{int(r.node)}.npz')
        z=np.load(geo);t=z['wall_tri'];u=z['axis']/np.linalg.norm(z['axis'])
        assert np.allclose(c,z['centroid'],atol=1e-5)
        assert np.isclose(va+vb,r.mother_volume,rtol=1e-8)
        surface=pv.PolyData(t.reshape(-1,3),np.c_[np.full(len(t),3),np.arange(len(t)*3).reshape(-1,3)].ravel())
        ic,q=surface.find_closest_cell(c,return_closest_point=True);q=np.asarray(q).reshape(3)
        distance=np.linalg.norm(q-c);exact,p=nearest_exact(t,c)
        assert abs(exact-distance)<1e-7,(r.event_id,exact,distance)
        rad=float((q-c)@u/R);absolute=distance/R
        normal=np.cross(t[ic,1]-t[ic,0],t[ic,2]-t[ic,0]);normal/=np.linalg.norm(normal)
        area,qbar,rms,n=wall_moments(t)
        wa=winding(tris[labs==a],c);wb=winding(tris[labs==b],c)
        assert abs(wa+wb-1)<1e-4,(r.event_id,wa,wb)
        tau=intersections(t,c,u)/R;nearest_tau=tau[np.argmin(abs(tau))] if len(tau) else np.nan
        if r.species=='Marchantia':
            tip=np.array(json.loads(r.tip_band_centroid));alt=tip-z['cap'];alt/=np.linalg.norm(alt)
        else:
            alt=(ca-cb) if r.daughter_a_inner else (cb-ca);alt/=np.linalg.norm(alt)
        inside_inner=(wa>.5 if r.daughter_a_inner else wb>.5) if r.n_inner_daughters==1 else None
        row={k:r[k] for k in ['event_id','specimen','specimen_short','species','generation','node','cells_a','cells_b','daughter_a_inner','daughter_b_inner','n_inner_daughters','group','angle_sealed_deg']}
        row.update(volume_a=va,volume_b=vb,mother_volume=va+vb,R=R,smaller_volume=min(va,vb),larger_volume=max(va,vb),volume_ratio=min(va,vb)/max(va,vb),smaller_fraction=min(va,vb)/(va+vb),inner_volume=(va if r.daughter_a_inner else vb) if r.n_inner_daughters==1 else np.nan,outer_volume=(vb if r.daughter_a_inner else va) if r.n_inner_daughters==1 else np.nan,actual_distance_R=absolute,radial_offset_R=rad,signed_distance_R=absolute*np.sign(rad),direction='inward' if rad>0 else 'outward',radial_offset_alt_axis_R=float((q-c)@alt/R),normal_radial_alignment=abs(normal@u),weak_radial=bool(abs(normal@u)<np.sin(np.pi/12)),axis_wall_intersection_R=nearest_tau,axis_wall_intersections=len(tau),wall_RMS_R=rms/R,wall_area=area,wall_centroid_distance_R=float(np.linalg.norm(qbar-c)/R),centroid_in_inner=inside_inner,inner_containment_sign_agrees=bool((rad>0)==(not inside_inner)) if inside_inner is not None else None,plane_distance_R=abs(float((c-qbar)@n))/R,legacy_distance_R=r.distance_R,centroid=json.dumps(c.tolist()),nearest_wall_point=json.dumps(q.tolist()),wall_centroid=json.dumps(qbar.tolist()),inward_axis=json.dumps(u.tolist()),closest_point_check_error=abs(exact-distance),volume_reproduction_error=max(abs(va-r.volume_a),abs(vb-r.volume_b)))
        rows.append(row);sources.append(geo)
    meshmeta.append({'file':str(meshpath),'sha256':hashlib.sha256(meshpath.read_bytes()).hexdigest()})
    if g.iloc[0].species=='Marchantia':
        img=next((meshpath.parents[2]/'raw/imaging').glob('*.tif'))
        with tf.TiffFile(img) as f:
            md=f.imagej_metadata;nx,dx=f.pages[0].tags[282].value;ny,dy=f.pages[0].tags[283].value
            spacing=np.array([dx/nx,dy/ny,float(md['spacing'])]);arr=f.asarray()
        assert md['unit']=='micron'
        mask=arr>0;dims=[]
        for dim in range(3):
            occ=np.flatnonzero(mask.any(axis=tuple(i for i in range(3) if i!=dim)));dims.append(occ[-1]-occ[0]+1)
        image_extent=np.array(dims[::-1])*spacing;mesh_extent=np.ptp(pts,axis=0)
        cellV=sum(volcent(tris[labs==l])[0] for l in np.unique(labs) if l>0)
        ratio=cellV/(int(mask.sum())*spacing.prod())
        cal.append({'specimen':specimen,'unit':'micron','spacing_xyz':spacing.tolist(),'mesh_extent_um':mesh_extent.tolist(),'label_extent_um':image_extent.tolist(),'mesh_to_label_volume_ratio':ratio,'image':str(img)})
        assert np.allclose(mesh_extent,image_extent,rtol=.05,atol=spacing.max()*3),(specimen,mesh_extent,image_extent)
        del arr,mask
    print('Measured',specimen,len(g),'events',flush=True)
events=pd.DataFrame(rows);events.to_csv(OUT/'events.csv',index=False)
events[events.species=='Marchantia'].to_csv(OUT/'marchantia_daughter_volumes.csv',index=False)
pd.DataFrame(cal).to_csv(OUT/'volume_calibration.csv',index=False)
qc={'n_events':len(events),'groups':events.groupby('group').size().to_dict(),'nearest_point_max_independent_error':events.closest_point_check_error.max(),'max_volume_difference_from_rounded_source':events.volume_reproduction_error.max(),'inner_containment_disagreements':events[(events.n_inner_daughters==1)&(~events.inner_containment_sign_agrees.astype('boolean').fillna(True))][['event_id','group','radial_offset_R']].to_dict('records'),'axis_sign_disagreements':events[events.axis_wall_intersection_R.notna()&(np.sign(events.radial_offset_R)!=np.sign(events.axis_wall_intersection_R))][['event_id','group','radial_offset_R','axis_wall_intersection_R']].to_dict('records'),'alternative_axis_sign_changes':events[np.sign(events.radial_offset_R)!=np.sign(events.radial_offset_alt_axis_R)][['event_id','group','radial_offset_R','radial_offset_alt_axis_R']].to_dict('records')}
(OUT/'measurement_qc.json').write_text(json.dumps(qc,ensure_ascii=False,indent=2),encoding='utf8')
(OUT/'provenance.json').write_text(json.dumps({'sources':[{'path':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in dict.fromkeys(sources)],'meshes':meshmeta,'method':'Retrospective mother volume centroid; nearest point on actual shared triangular interface. Radial projection along saved inward axis. No fitted plane substituted for primary centroid distance.'},ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(qc,ensure_ascii=True,indent=2))
