from pathlib import Path
import json,itertools
import numpy as np,pandas as pd
from scipy.stats import rankdata,spearmanr
from statsmodels.stats.multitest import multipletests

P=Path(__file__).parent
d=pd.read_csv(P/'features.csv')
plan=json.loads((P/'analysis_plan.json').read_text())
features=plan['primary_features']
assert len(d)==79
RNG=np.random.default_rng(20261002)

def centered(a,groups):
    r=rankdata(a).astype(float)
    for g in np.unique(groups):r[groups==g]-=r[groups==g].mean()
    return r

def statistic(x,y,g):
    rx,ry=centered(x,g),centered(y,g)
    return np.dot(rx,ry)/np.sqrt((rx@rx)*(ry@ry))

def test(frame,feature,outcome='angle_deg',nperm=19999,boot=3000):
    q=frame[[feature,outcome,'specimen']].dropna()
    x,y=q[feature].to_numpy(),q[outcome].to_numpy()
    g=pd.factorize(q.specimen)[0];G=np.unique(g);idx=[np.flatnonzero(g==k) for k in G]
    rx,ry=centered(x,g),centered(y,g)
    den=np.linalg.norm(rx)*np.linalg.norm(ry)
    corr=float(rx@ry/den)
    Y=np.tile(ry,(nperm,1))
    for ii in idx:
        orders=np.argsort(RNG.random((nperm,len(ii))),axis=1)
        Y[:,ii]=ry[ii][orders]
    null=Y@rx/den
    p=(1+np.count_nonzero(np.abs(null)>=abs(corr)-1e-12))/(nperm+1)
    # Exact sign flips of embryo-level null score contributions. A sensitivity
    # analysis requiring independent, symmetrically distributed cluster scores.
    score=np.array([rx[ii]@ry[ii] for ii in idx])
    signs=np.array(list(itertools.product([-1,1],repeat=len(idx))))
    cp=np.mean(np.abs(signs@score)>=abs(score.sum())-1e-10)
    bs=[]
    for _ in range(boot):
        pick=RNG.choice(len(idx),len(idx),replace=True)
        ix=np.concatenate([idx[i] for i in pick])
        ng=np.concatenate([np.full(len(idx[i]),j) for j,i in enumerate(pick)])
        bs.append(statistic(x[ix],y[ix],ng))
    ci=np.quantile(bs,[.025,.975]) if bs else [np.nan,np.nan]
    loo=[statistic(x[g!=k],y[g!=k],g[g!=k]) for k in G]
    return dict(feature=feature,n=len(q),embryos=len(G),pooled_rho=spearmanr(x,y).statistic,
        within_rho=corr,permutation_p=p,cluster_score_p=float(cp),
        bootstrap_low=ci[0],bootstrap_high=ci[1],loo_min=min(loo),loo_max=max(loo),
        median_inner=frame.loc[frame.n_inner_daughters>0,feature].median(),
        median_no_inner=frame.loc[frame.n_inner_daughters==0,feature].median())

r=pd.DataFrame([test(d,f) for f in features])
r['holm_p']=multipletests(r.permutation_p,method='holm')[1]
r['holm_cluster_score_p']=multipletests(r.cluster_score_p,method='holm')[1]
r.to_csv(P/'primary_results.csv',index=False)
print('PRIMARY RESULTS\n'+r.round(5).to_string(index=False),flush=True)

checks=[]
sets=[('all_whole_surface',d,'angle_surface_whole_deg'),('all_radial',d,'angle_radial_deg'),
    ('generation_4_only',d[d.generation==4],'angle_deg'),
    ('exclude_unbalanced_embryo',d[~d.specimen.str.contains('250711_6-5')],'angle_deg'),
    ('hull_ratio_le_1p15',d[d.hull_volume_ratio<=1.15],'angle_deg'),
    ('inner_cells_only',d[d.n_inner_daughters>0],'angle_deg'),
    ('no_inner_cells_only',d[d.n_inner_daughters==0],'angle_deg')]
for name,frame,y in sets:
    for f in features:
        rr=test(frame,f,y,nperm=4999,boot=0);rr['subset']=name;rr['outcome']=y;checks.append(rr)
for f in ['taper_A80_A50','taper_A90_A50','effective_tip_angle_deg','hull_taper_A85_A50','outer_fraction','PCA_longaxis_vs_surface_deg','depth_total_R','mother_volume']:
    rr=test(d,f,nperm=4999,boot=0);rr['subset']='secondary';rr['outcome']='angle_deg';checks.append(rr)
ss=pd.DataFrame(checks);ss.to_csv(P/'sensitivity_results.csv',index=False)
print('SENSITIVITIES\n'+ss[['subset','feature','n','within_rho','permutation_p']].round(5).to_string(index=False),flush=True)

# Partial rank associations after accounting for mother volume and the embryo.
partials=[]
for f in features:
    x=centered(d[f],d.specimen.to_numpy());y=centered(d.angle_deg,d.specimen.to_numpy())
    z=centered(d.mother_volume,d.specimen.to_numpy())
    xx=x-z*(z@x)/(z@z);yy=y-z*(z@y)/(z@z)
    partials.append(dict(feature=f,within_partial_rho_volume=xx@yy/np.sqrt((xx@xx)*(yy@yy))))
pd.DataFrame(partials).to_csv(P/'volume_adjusted_descriptive.csv',index=False)
summary=d.groupby('specimen').agg(n=('node','size'),inner=('n_inner_daughters','sum'),angle_median=('angle_deg','median'),min_angle=('angle_deg','min'),max_angle=('angle_deg','max'))
summary.to_csv(P/'embryo_summary.csv')
d[features].corr(method='spearman').to_csv(P/'feature_correlations.csv')
print('Finished statistics; seed 20261002.',flush=True)
