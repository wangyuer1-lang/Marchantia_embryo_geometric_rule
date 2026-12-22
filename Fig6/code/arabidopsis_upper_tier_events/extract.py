from pathlib import Path
import ast, importlib.util, json, hashlib, sys, shutil
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

P=Path(__file__).resolve().parent
ROOT=P.parents[1]
OUT=ROOT/'outputs/marchantia_vs_arabidopsis_upper_tier_analysis'
OUT.mkdir(parents=True,exist_ok=True)
BASE=Path('<local>/PCA_AXIS_COMPARISON')
AT=BASE/'division_plane_vs_epidermis_16cell_At'
SRC=AT/'02_measure_angles.py'
SEAL=AT/'10_seal_attachment_face.py'
OLD_FEATURE=ROOT/'work/marchantia-shape-angle/extract_features.py'
TIER=ROOT/'outputs/arabidopsis_tier_inner_outer_centroid_analysis/events.csv'
OLD_PROV=ROOT/'outputs/arabidopsis_tier_inner_outer_centroid_analysis/provenance.json'
MP_TABLE=ROOT/'outputs/marchantia_mother_cell_shape_analysis/all_79_events.csv'

def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def pure_function(path,name,env):
    tree=ast.parse(path.read_text(encoding='utf-8'))
    funcs=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name==name]
    assert len(funcs)==1
    exec(compile(ast.Module(body=funcs,type_ignores=[]),str(path),'exec'),env)
    return env[name]

spec=importlib.util.spec_from_file_location('original_at_angle',SRC)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
# Import pure functions only: do not execute the old output-producing scripts.
volume_moments=pure_function(OLD_FEATURE,'volume_moments',{'np':np})
seal=pure_function(SEAL,'attachment_face',{'np':np,'cKDTree':cKDTree,'meas':m,'GROW_ANGLE':35.})
checked=json.loads(OLD_PROV.read_text(encoding='utf-8'))
mesh_prov={r['specimen']:r for r in checked['meshes']}
sources=[SRC,SEAL,OLD_FEATURE,TIER,OLD_PROV,MP_TABLE,AT/'inner_outer_by_cell.csv',AT/'species_comparison_events.csv',P/'analysis_plan.json']
initial_hashes={str(f):digest(f) for f in sources}
for record in checked['sources']:
    if record['file'] in initial_hashes:assert initial_hashes[record['file']]==record['sha256'],record['file']

tiers=pd.read_csv(TIER)
d=tiers[tiers.tier.eq('Upper')].copy()
assert len(d)==32 and d.specimen.nunique()==8 and (d.groupby('specimen').size()==4).all()
assert d.generation.eq(4).all() and d.n_inner_daughters.eq(1).all()
cells=pd.read_csv(AT/'inner_outer_by_cell.csv')
assert cells.is_inner.dtype==bool
rows=[];mesh_sources=[]
for name,g in d.groupby('specimen',sort=True):
    lineage=AT/'lineage'/f'{name}.json'
    rec=json.loads(lineage.read_text(encoding='utf-8'))
    mesh=Path(rec['mesh'])
    assert digest(mesh)==mesh_prov[name]['sha256'],name
    assert digest(lineage)==mesh_prov[name]['lineage_sha256'],name
    emb=m.Embryo(mesh,exclude=rec['excluded_labels'])
    inner=cells.loc[(cells.specimen==name)&cells.is_inner,'label'].astype(int).tolist()
    assert len(inner)==8
    exterior_open=emb.exterior.copy()
    face=seal(emb,inner)
    emb.exterior=exterior_open&~face
    for _,r in g.iterrows():
        a,b=int(r.cells_a),int(r.cells_b)
        labels=[a,b]
        union=np.isin(emb.lab,labels)
        ep=union&emb.exterior
        area=emb.area[ep];A=area.sum()
        assert A>0
        cap=(area[:,None]*emb.cen[ep]).sum(0)/A
        vec=(area[:,None]*emb.out_nrm[ep]).sum(0)
        axis=-m.unit(vec)
        V,centroid,ev,U=volume_moments(emb,labels)
        R=(3*V/(4*np.pi))**(1/3)
        pp=np.unique(np.round(emb.points[emb.group_point_idx(labels)],7),axis=0)
        projections=(pp-cap)@axis
        depth=float(projections.max())
        wall=emb.wall_from_points([a],[b]);assert wall is not None
        local=emb.surface_normal(labels,wall=wall['points'],radius=R)
        angle=m.acute(wall['normal'],local['normal'])
        angle_whole=m.acute(wall['normal'],-axis)
        V_error=(V-r.mother_volume)/V
        angle_error=angle-r.angle_sealed_deg
        axis_error=float(np.linalg.norm(axis-np.array(json.loads(r.inward_axis))))
        assert abs(V_error)<1e-8,(name,V_error)
        assert abs(angle_error)<.006,(name,angle_error)
        assert axis_error<1e-8,(name,axis_error)
        assert depth>0 and np.isfinite(depth/R)
        # Distinguish complete mother epidermis from the localized angular reference.
        cap_open_sel=union&exterior_open
        op_a=emb.area[cap_open_sel];op_A=op_a.sum()
        op_cap=(emb.cen[cap_open_sel]*op_a[:,None]).sum(0)/op_A
        op_axis=-m.unit((emb.out_nrm[cap_open_sel]*op_a[:,None]).sum(0))
        op_depth=((pp-op_cap)@op_axis).max()/R
        rows.append(dict(species='Arabidopsis',tier='Upper',event_id=r.event_id,specimen=name,specimen_short=r.specimen_short,node=int(r.node),cells_a=a,cells_b=b,generation=int(r.generation),n_inner_daughters=int(r.n_inner_daughters),
            inward_depth_R=depth/R,depth_raw=depth,equivalent_radius=R,mother_volume=V,
            angle_deg=float(r.angle_sealed_deg),recomputed_angle_deg=angle,whole_angle_deg=angle_whole,
            angle_reproduction_error=angle_error,volume_relative_error=V_error,axis_reproduction_error=axis_error,
            inward_depth_R_unsealed=op_depth,whole_surface_coherence=float(np.linalg.norm(vec)/A),
            mother_exterior_area=float(A),attachment_area_removed=float(emb.area[face&union].sum()),
            cap_centroid=json.dumps(cap.tolist()),axis_inward=json.dumps(axis.tolist()),mother_centroid=json.dumps(centroid.tolist()),mesh_path=str(mesh)))
    mesh_sources.append({'specimen':name,'mesh':str(mesh),'sha256':digest(mesh),'lineage':str(lineage),'lineage_sha256':digest(lineage),'excluded_labels':rec['excluded_labels'],'upper_events':len(g)})
    print(name,'4 upper events checked',flush=True)
at=pd.DataFrame(rows)
at.to_csv(OUT/'arabidopsis_upper_events.csv',index=False,encoding='utf-8-sig')
mp=pd.read_csv(MP_TABLE)
assert len(mp)==79 and mp.specimen.nunique()==10
mp['tier']='All';mp['whole_angle_deg']=mp.recomputed_whole_angle_deg
mp['equivalent_radius']=(3*mp.mother_volume/(4*np.pi))**(1/3)
mp['angle_deg']=mp.angle_sealed_deg
assert (mp.angle_deg-mp.recomputed_angle_deg).abs().max()<.006
columns=['species','tier','event_id','specimen','specimen_short','node','cells_a','cells_b','generation','n_inner_daughters','inward_depth_R','depth_raw','equivalent_radius','mother_volume','angle_deg','recomputed_angle_deg','whole_angle_deg','mesh_path']
all_data=pd.concat([mp[columns],at[columns]],ignore_index=True)
assert not all_data.duplicated(['species','event_id']).any()
all_data['primary_included']=all_data.generation.eq(4)
all_data.to_csv(OUT/'all_events_with_inclusion.csv',index=False,encoding='utf-8-sig')
primary=all_data[all_data.primary_included].copy()
assert len(primary)==110
primary.to_csv(OUT/'primary_events.csv',index=False,encoding='utf-8-sig')
for f,h in initial_hashes.items():assert digest(f)==h,('Source changed during extraction',f)
prov={'python':sys.executable,'source_files':[{'file':f,'sha256':h} for f,h in initial_hashes.items()],'arabidopsis_meshes':mesh_sources,'original_sources_unchanged':True,'function_reuse':'Unchanged volume_moments and attachment_face pure functions extracted by AST; the old scripts were not run.',
      'geometry_qc':{'upper_events':len(at),'embryos':int(at.specimen.nunique()),'max_abs_angle_reproduction_error_deg':float(at.angle_reproduction_error.abs().max()),'max_volume_relative_error':float(at.volume_relative_error.abs().max()),'max_axis_reproduction_error':float(at.axis_reproduction_error.max()),'max_DR_unsealed_difference':float((at.inward_depth_R-at.inward_depth_R_unsealed).abs().max())}}
(OUT/'source_provenance.json').write_text(json.dumps(prov,ensure_ascii=False,indent=2),encoding='utf-8')
shutil.copy2(P/'analysis_plan.json',OUT/'analysis_plan.json')
print(json.dumps(prov['geometry_qc'],indent=2),flush=True)
