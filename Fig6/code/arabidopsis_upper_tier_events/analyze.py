from pathlib import Path
import ast,json,itertools
import numpy as np
import pandas as pd
from scipy.stats import rankdata,spearmanr
from statsmodels.stats.multitest import multipletests

P=Path(__file__).resolve().parent
ROOT=P.parents[1]
OUT=ROOT/'outputs/marchantia_vs_arabidopsis_upper_tier_analysis'
all_data=pd.read_csv(OUT/'all_events_with_inclusion.csv')
d=all_data[all_data.primary_included].copy()
OLD=ROOT/'work/marchantia-shape-angle/analyze.py'
tree=ast.parse(OLD.read_text(encoding='utf-8'))
env={'np':np,'pd':pd,'itertools':itertools,'rankdata':rankdata,'spearmanr':spearmanr,'RNG':np.random.default_rng(20261004)}
names=['centered','statistic','test']
funcs=[f for f in tree.body if isinstance(f,ast.FunctionDef) and f.name in names]
assert len(funcs)==3
exec(compile(ast.Module(body=funcs,type_ignores=[]),str(OLD),'exec'),env)
test,centered,statistic=env['test'],env['centered'],env['statistic']

primary=[]
for species,g in d.groupby('species'):
    r=test(g,'inward_depth_R');r['species']=species
    primary.append(r)
primary=pd.DataFrame(primary)
primary['holm_p_two_species']=multipletests(primary.permutation_p,method='holm')[1]
primary['holm_cluster_score_p_two_species']=multipletests(primary.cluster_score_p,method='holm')[1]
primary.to_csv(OUT/'primary_statistics.csv',index=False)
mp=d[d.species.eq('Marchantia')];at=d[d.species.eq('Arabidopsis')]
assert np.isclose(primary.set_index('species').loc['Marchantia','within_rho'],-.7304667257679004)

checks=[('Marchantia_original_79',all_data[all_data.species.eq('Marchantia')],'angle_deg'),
        ('Marchantia_generation4_inner_only',mp[mp.n_inner_daughters.gt(0)],'angle_deg'),
        ('Marchantia_generation4_no_inner',mp[mp.n_inner_daughters.eq(0)],'angle_deg'),
        ('Marchantia_generation4_whole_surface',mp,'whole_angle_deg'),
        ('Arabidopsis_upper_whole_surface',at,'whole_angle_deg'),
        ('Arabidopsis_upper_exclude_Col0_654',at[at.specimen_short.ne('Col0_654')],'angle_deg'),
        ('Arabidopsis_upper_exclude_ancestor_conflicts',at[~at.specimen_short.isin(['Col0_632','Col_004'])],'angle_deg')]
sens=[]
for name,g,outcome in checks:
    r=test(g,'inward_depth_R',outcome,nperm=19999,boot=3000)
    r.update(subset=name,outcome=outcome);sens.append(r)
pd.DataFrame(sens).to_csv(OUT/'sensitivity_statistics.csv',index=False)

summ=[]
groups=[('Marchantia_all_fourth',mp),('Marchantia_no_inner',mp[mp.n_inner_daughters.eq(0)]),('Marchantia_inner',mp[mp.n_inner_daughters.gt(0)]),('Arabidopsis_upper',at)]
for name,g in groups:
    r={'group':name,'events':len(g),'embryos':int(g.specimen.nunique()),'inner_formed':int(g.n_inner_daughters.gt(0).sum())}
    for label,col in [('DR','inward_depth_R'),('angle','angle_deg')]:
        r.update({label+'_'+name:float(v) for name,v in zip(['min','q1','median','q3','max'],g[col].quantile([0,.25,.5,.75,1]))})
    summ.append(r)
pd.DataFrame(summ).to_csv(OUT/'group_summary.csv',index=False)

emb=[];partials=[];loo=[]
for species,g in d.groupby('species'):
    for name,sub in g.groupby('specimen'):
        emb.append({'species':species,'specimen':name,'events':len(sub),'DR_median':sub.inward_depth_R.median(),'angle_median':sub.angle_deg.median(),'pooled_rho_within_single_embryo':spearmanr(sub.inward_depth_R,sub.angle_deg).statistic})
        rest=g[g.specimen.ne(name)]
        loo.append({'species':species,'omitted_embryo':name,'within_rho':statistic(rest.inward_depth_R.to_numpy(),rest.angle_deg.to_numpy(),rest.specimen.to_numpy())})
    x=centered(g.inward_depth_R.to_numpy(),g.specimen.to_numpy());y=centered(g.angle_deg.to_numpy(),g.specimen.to_numpy());z=centered(g.mother_volume.to_numpy(),g.specimen.to_numpy())
    xx=x-z*(z@x)/(z@z);yy=y-z*(z@y)/(z@z)
    partials.append({'species':species,'volume_adjusted_within_rank_correlation':float(xx@yy/np.sqrt((xx@xx)*(yy@yy)))})
pd.DataFrame(emb).to_csv(OUT/'embryo_summary.csv',index=False)
pd.DataFrame(loo).to_csv(OUT/'leave_one_embryo_out.csv',index=False)
pd.DataFrame(partials).to_csv(OUT/'volume_adjusted_statistics.csv',index=False)

combined={'events':len(d),'embryos':int(d.specimen.nunique()),'pooled_spearman_descriptive_only':float(spearmanr(d.inward_depth_R,d.angle_deg).statistic),'not_a_shared_rule_test':True}
stats={'primary':primary.to_dict('records'),'sensitivity':sens,'group_summary':summ,'volume_adjusted':partials,'combined':combined,
       'note':'Primary reference excludes the single Marchantia generation-5 event. All 32 Arabidopsis Upper events form an inner cell; no binary discrimination analysis is possible for that subset. Bootstrap clusters are embryos, and permutations are within embryos. The embryo-cluster sign-flip sensitivity assumes symmetric independent cluster scores.'}
def finite(o):
    if isinstance(o,dict):return {k:finite(v) for k,v in o.items()}
    if isinstance(o,list):return [finite(v) for v in o]
    if isinstance(o,(float,np.floating)) and not np.isfinite(o):return None
    if isinstance(o,np.generic):return o.item()
    return o
(OUT/'statistics.json').write_text(json.dumps(finite(stats),ensure_ascii=False,indent=2),encoding='utf-8')
print(primary[['species','n','embryos','pooled_rho','within_rho','bootstrap_low','bootstrap_high','permutation_p','holm_p_two_species','cluster_score_p','loo_min','loo_max']].round(6).to_string(index=False),flush=True)
print(pd.DataFrame(sens)[['subset','n','within_rho','permutation_p','cluster_score_p','bootstrap_low','bootstrap_high']].round(6).to_string(index=False),flush=True)
print(pd.DataFrame(summ).round(4).to_string(index=False),flush=True)
