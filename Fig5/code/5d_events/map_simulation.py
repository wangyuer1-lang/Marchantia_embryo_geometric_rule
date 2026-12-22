from pathlib import Path
import pandas as pd,re,json
HERE=Path('<local>/fig5-inner-20261007');ROOT=HERE.parents[1]
BASE=Path('<local>/PCA_AXIS_COMPARISON')
raw=pd.read_csv(HERE/'simulation-input.csv')
pairs=pd.read_csv(BASE/'inner_outer_radial_axis_16cell/inner_outer_volume_final.csv')
mp=pd.read_csv(ROOT/'outputs/marchantia_fourth_division_plane_check/events.csv')
at=pd.read_csv(ROOT/'outputs/arabidopsis_tier_inner_outer_centroid_analysis/events.csv')
rows=[]
for _,r in raw.iterrows():
    key=r.cell_id.split('__',1)[1]
    meta={'source_group':r.group,'group':'MP_no' if r.group.startswith('type') else ('MP_inner' if r.group=='Mp' else 'AT'), 'specimen':'','match_status':'unmatched'}
    if r.group.startswith('type'):
        short,node=re.match(r'16 cell_(.*?)(?:_cleaned)?_(\d+)$',key).groups()
        meta['specimen']=short
        match=mp[(mp.specimen_short==short)&(mp.node==int(node))]
    else:
        p=pairs[pairs.pair==key]
        if len(p)!=1:
            meta['match_status']='pair_id_not_found';rows.append({**r.to_dict(),**meta});continue
        a,b=int(p.iloc[0].inner_label),int(p.iloc[0].outer_label)
        short=re.match(r'16 cell_(.*?_A1)',key)[1] if r.group=='Mp' else re.match(r'16c_(Col0?_\d+)',key)[1]
        meta.update(specimen=short,inner_label=a,outer_label=b)
        tab=mp if r.group=='Mp' else at
        match=tab[(tab.specimen_short==short)&(((tab.cells_a==a)&(tab.cells_b==b))|((tab.cells_a==b)&(tab.cells_b==a)))]
    if len(match)==1:
        rr=match.iloc[0];meta.update(match_status='matched',event_id=rr.event_id,matched_inner=int(rr.n_inner_daughters),generation=int(rr.generation))
        if r.group=='At':meta.update(tier=rr.tier,group='AT_'+rr.tier.lower())
    rows.append({**r.to_dict(),**meta})
d=pd.DataFrame(rows);d.to_csv(HERE/'simulation-mapped.csv',index=False)
print(d.groupby(['source_group','match_status','group'],dropna=False).size().to_string())
print('Matched outcome disagreements',d[((d.group=='MP_no')&(d.matched_inner>0))|((d.group=='MP_inner')&(d.matched_inner==0))].to_json(orient='records'))
print(d[d.match_status!='matched'][['cell_id','specimen','match_status']].to_json(orient='records'))
print(pairs[pairs.species=='At'][['pair','inner_label','outer_label']].to_json(orient='records'))
