from pathlib import Path
import json
import numpy as np,pandas as pd
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests
from exact_stats import exact_signed_rank
HERE=Path('<local>/fig5-inner-20261007');ROOT=HERE.parents[1];OUT=ROOT/'outputs/Fig5_inner_outer_reanalysis_20261007'
s=pd.read_csv(HERE/'simulation-mapped.csv')
s['audit_status']='included'
s.loc[s.match_status!='matched','audit_status']='no current fourth-division match'
# Curated inner/outer pair IDs identify both daughters explicitly. For the
# three duplicate identities, keep this designated pair result, never select
# a version based on its angle. Alternative node-ID results stay in the audit.
explicit=set(s.loc[s.source_group=='Mp','event_id'].dropna())
dup=s.source_group.isin(['type1','type2']) & s.event_id.isin(explicit)
s.loc[dup,'audit_status']='duplicate identity; alternate result retained for sensitivity'
s['plot_group']=s['group']
s.loc[(s.matched_inner==1)&s.source_group.isin(['type1','type2']),'plot_group']='MP_inner'
s['reclassified_from_source']=s.source_group.isin(['type1','type2'])&(s.matched_inner==1)
use=s[s.audit_status=='included'].copy();assert use.event_id.is_unique
assert len(use)==97 and use.groupby('plot_group').size().to_dict()=={'AT_lower':16,'AT_upper':14,'MP_inner':15,'MP_no':52}
s.to_csv(OUT/'simulation_record_audit.csv',index=False)
use.to_csv(OUT/'simulation_events.csv',index=False)
summary=[];tests=[];embryo=[]
rng=np.random.default_rng(20261007)
for gp,g in use.groupby('plot_group'):
    row={'group':gp,'n':len(g),'embryos':g.specimen.nunique()}
    for metric in ['angle','percentile']:
        a='angle_a_deg' if metric=='angle' else 'percentile_a';b='angle_c_deg' if metric=='angle' else 'percentile_c'
        delta=g[b]-g[a]
        for col in [a,b]:
            row.update({col+'_median':g[col].median(),col+'_q1':g[col].quantile(.25),col+'_q3':g[col].quantile(.75)})
        row[metric+'_decreased_n']=int((delta<-1e-8).sum());row[metric+'_increased_n']=int((delta>1e-8).sum());row[metric+'_unchanged_n']=int((abs(delta)<=1e-8).sum())
        temp=g.assign(delta=delta).groupby('specimen').agg(before=(a,'median'),after=(b,'median'),paired_change=('delta','median'))
        dif=temp.paired_change.to_numpy();w,p=exact_signed_rank(dif)
        bt=np.median(rng.choice(dif,size=(20000,len(dif)),replace=True),axis=1)
        tests.append({'group':gp,'metric':metric,'n_embryos':len(dif),'median_paired_change':float(np.median(dif)),'CI_low':float(np.quantile(bt,.025)),'CI_high':float(np.quantile(bt,.975)),'W':w,'P':p})
        for name,r in temp.iterrows():embryo.append({'group':gp,'metric':metric,'specimen':name,**r.to_dict()})
    summary.append(row)
sumdf=pd.DataFrame(summary);testdf=pd.DataFrame(tests)
for metric,g in testdf.groupby('metric'):testdf.loc[g.index,'P_Holm']=multipletests(g.P,method='holm')[1]
sumdf.to_csv(OUT/'simulation_summary.csv',index=False);testdf.to_csv(OUT/'simulation_tests.csv',index=False);pd.DataFrame(embryo).to_csv(OUT/'simulation_embryo_summary.csv',index=False)
# Alternative duplicate versions, and all original rows, are explicit sensitivity analyses.
alt=use.copy()
for _,r in s[dup].iterrows():
    for col in ['angle_a_deg','angle_c_deg','percentile_a','percentile_c']:
        alt.loc[alt.event_id==r.event_id,col]=r[col]
alt.to_csv(OUT/'simulation_alternative_duplicate_versions.csv',index=False)
checks=[]
for label,tab,groupcol in [('harmonized primary',use,'plot_group'),('alternate duplicate versions',alt,'plot_group'),('original source groups',s.assign(source_merged=np.where(s.source_group.isin(['type1','type2']),'type1+type2',s.source_group)),'source_merged')]:
    for gp,g in tab.groupby(groupcol):checks.append({'version':label,'group':gp,'n':len(g),'angle_a_median':g.angle_a_deg.median(),'angle_c_median':g.angle_c_deg.median(),'percentile_a_median':g.percentile_a.median(),'percentile_c_median':g.percentile_c.median()})
pd.DataFrame(checks).to_csv(OUT/'simulation_sensitivity.csv',index=False)
print(sumdf[['group','n','embryos','angle_a_deg_median','angle_c_deg_median','percentile_a_median','percentile_c_median']].to_string(index=False))
print(testdf.to_string(index=False))
