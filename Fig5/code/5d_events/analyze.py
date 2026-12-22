from pathlib import Path
import json,itertools
import numpy as np,pandas as pd
from scipy.stats import wilcoxon,mannwhitneyu,spearmanr
from statsmodels.stats.multitest import multipletests
from exact_stats import exact_signed_rank
HERE=Path('<local>/fig5-inner-20261007');ROOT=HERE.parents[1];OUT=ROOT/'outputs/Fig5_inner_outer_reanalysis_20261007'
d=pd.read_csv(OUT/'events.csv');rng=np.random.default_rng(20261007)
metrics=['angle_sealed_deg','volume_ratio','smaller_fraction','inner_volume','outer_volume','smaller_volume','larger_volume','actual_distance_R','radial_offset_R','signed_distance_R','wall_RMS_R','plane_distance_R']
rows=[]
for group,g in d.groupby('group'):
    s={'group':group,'n':len(g),'embryos':g.specimen.nunique(),'inward':int((g.radial_offset_R>0).sum()),'outward':int((g.radial_offset_R<0).sum()),'weak_radial_n':int(g.weak_radial.sum())}
    for m in metrics:
        x=g[m].dropna()
        if len(x):s.update({m+'_median':x.median(),m+'_q1':x.quantile(.25),m+'_q3':x.quantile(.75)})
    rows.append(s)
summary=pd.DataFrame(rows);summary.to_csv(OUT/'group_summary.csv',index=False)
em=d.groupby(['specimen','group'])[metrics].median().reset_index();em.to_csv(OUT/'embryo_medians.csv',index=False)
tests=[]
def paired_test(diff,metric,comparison,family):
    diff=np.asarray(diff,float);w,p=exact_signed_rank(diff)
    b=np.median(rng.choice(diff,size=(20000,len(diff)),replace=True),axis=1)
    return dict(metric=metric,comparison=comparison,family=family,n_embryos=len(diff),effect_median=float(np.median(diff)),CI_low=float(np.quantile(b,.025)),CI_high=float(np.quantile(b,.975)),statistic=w,P=p,test='paired embryo median differences, exact two-sided signed-rank sign permutation')
for metric in ['volume_ratio','actual_distance_R','radial_offset_R','wall_RMS_R']:
    tab=em.pivot(index='specimen',columns='group',values=metric)[['MP_no','MP_inner']].dropna()
    tests.append(paired_test(tab.MP_inner-tab.MP_no,metric,'MP inner minus no inner','Marchantia primary'))
for metric in ['actual_distance_R','radial_offset_R','wall_RMS_R']:
    tab=em.pivot(index='specimen',columns='group',values=metric)[['AT_upper','AT_lower']].dropna()
    tests.append(paired_test(tab.AT_upper-tab.AT_lower,metric,'AT upper minus lower','Arabidopsis tiers'))
for group in ['MP_no','MP_inner','AT_upper','AT_lower']:
    x=em[em.group==group].radial_offset_R
    tests.append(paired_test(x,'radial_offset_R',group+' vs zero','Directional tests'))
inner=d[d.group=='MP_inner'].copy();inner['volume_difference']=inner.inner_volume-inner.outer_volume
di=inner.groupby('specimen').volume_difference.median()
tests.append(paired_test(di,'inner_minus_outer_volume','MP inner vs outer daughters','Paired daughter volumes'))
for group in ['MP_no','MP_inner']:
    g=d[d.group==group];q=g.groupby('specimen').agg(volume_ratio=('volume_ratio','median'),distance=('actual_distance_R','median'))
    rho,p=spearmanr(q.volume_ratio,q.distance)
    tests.append(dict(metric='volume_ratio vs actual_distance_R',comparison=group,family='Exploratory associations',n_embryos=len(q),effect_median=float(rho),P=float(p),test='Spearman across embryo medians'))
t=pd.DataFrame(tests)
for family,g in t.groupby('family'):
    t.loc[g.index,'P_Holm']=multipletests(g.P,method='holm')[1]
t.to_csv(OUT/'statistical_tests.csv',index=False)
# Track how using a plane rather than the observed surface changes the answer.
d['plane_minus_actual_R']=d.plane_distance_R-d.actual_distance_R
d['legacy_minus_actual_R']=d.legacy_distance_R-d.actual_distance_R
sense=d.groupby('group').agg(n=('event_id','size'),plane_median=('plane_distance_R','median'),actual_median=('actual_distance_R','median'),median_plane_minus_actual=('plane_minus_actual_R','median'),legacy_median=('legacy_distance_R','median'),median_legacy_minus_actual=('legacy_minus_actual_R','median'),alt_axis_sign_changes=('event_id','size'))
for group,g in d.groupby('group'):
    sense.loc[group,'alt_axis_sign_changes']=sum(np.sign(g.radial_offset_R)!=np.sign(g.radial_offset_alt_axis_R))
sense.to_csv(OUT/'method_sensitivity.csv')
print(summary[['group','n','embryos','volume_ratio_median','actual_distance_R_median','radial_offset_R_median','inward','outward','wall_RMS_R_median']].to_string(index=False))
print(t[['metric','comparison','n_embryos','effect_median','P','P_Holm']].to_string(index=False))
print('All inner daughters smaller:',int((inner.inner_volume<inner.outer_volume).sum()),'/',len(inner))
