"""Do not replace frozen predictions: bound MAE changes under near-tied alternatives."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.special import gammaln,gammaincc
from scipy.stats import nbinom,poisson
H=Path(__file__).resolve().parent;ROOT=H.parents[1]
DES=json.loads((ROOT/'02_simulation/mobility_design_v8.json').read_text())
TOL=1e-10;BETA=.5
GROUP=['run_id','mobility_id','pop_arm','n_cities','level','rep','window','design','lambda_mut']
rows=[];tails=[]
for file in sorted((H/'pairs').glob('*.csv.gz')):
    mid=file.name.replace('.csv.gz','');d=pd.read_csv(file)
    M=np.array(DES[mid]['M']);C=M@M.T;P=C/C.sum(axis=1)[:,None]
    nu=float((BETA*P).max())
    # Proper weighted renewal process: arrivals are dominated by a rate-nu Poisson clock.
    # Beyond k=651, sum of endpoint arrival densities <= nu Pr(Pois(nu*T)>=651).
    # Integrating the untruncated Gamma gives a conservative negative-binomial tail bound;
    # dividing by peak score further upper-bounds the omitted normalized mass.
    boundlog=(np.log(nu)+nbinom.logsf(650,d.N_snp.to_numpy()+1,d.lambda_mut.to_numpy()/(d.lambda_mut.to_numpy()+nu))
              -poisson.logcdf(d.N_snp.to_numpy(),d.lambda_mut.to_numpy()*d.delta.to_numpy())-d.edge_weighted_log_peak.to_numpy())
    d['tail_bound_log']=boundlog
    pw=np.stack([np.linalg.matrix_power(P,k) for k in range(1,652)])
    N=d.N_snp.to_numpy()[:,None];delta=d.delta.to_numpy()[:,None];lam=d.lambda_mut.to_numpy()[:,None]
    A=d.city_A.to_numpy(dtype=int)-1;B=d.city_B.to_numpy(dtype=int)-1
    for model,field in [('V0','pred_K_v0_unbounded'),('V1','pred_K_v1_unbounded')]:
        chosen=d[field].to_numpy(dtype=int)
        cand=np.clip(chosen[:,None]+np.array([-1,0,1])[None,:],1,651);m=cand-1
        shape=N+m+1
        ls=m*np.log(BETA)-gammaln(m+1)+gammaln(shape)-shape*np.log(lam+BETA)+np.log(gammaincc(shape,(lam+BETA)*delta))
        if model=='V1':ls+=np.log(pw[cand-1,A[:,None],B[:,None]])
        near=ls>=ls.max(axis=1)[:,None]-TOL
        assert np.all(ls.max(axis=1)-ls[:,1]<=TOL)
        d[model+'_near_min']=np.min(np.where(near,cand,10000),axis=1)
        d[model+'_near_max']=np.max(np.where(near,cand,-1),axis=1)
    for keys,z in d.groupby(GROUP,sort=False):
        common=dict(zip(GROUP,keys));truth=z.true_K.to_numpy()
        lm=float(z.tail_bound_log.max())
        tails.append(dict(**common,n=len(z),max_log_relative_tail_bound=lm,max_relative_tail_bound=float(np.exp(lm))))
        for base in ['V0','V1']:
            lo=z[base+'_near_min'].to_numpy();hi=z[base+'_near_max'].to_numpy()
            basebest=np.maximum.reduce([lo-truth,truth-hi,np.zeros(len(z))]);baseworst=np.maximum(abs(lo-truth),abs(hi-truth))
            for model,lab in [('Edge-raw','edge_raw'),('Edge-weighted','edge_weighted')]:
                nl=z[lab+'_pred_near_min'].to_numpy();nh=z[lab+'_pred_near_max'].to_numpy()
                newbest=np.maximum.reduce([nl-truth,truth-nh,np.zeros(len(z))]);newworst=np.maximum(abs(nl-truth),abs(nh-truth))
                low=float(np.mean(newbest-baseworst));high=float(np.mean(newworst-basebest))
                rows.append(dict(**common,baseline=base,model=model,n=len(z),delta_MAE_lower=low,delta_MAE_upper=high,
                    robust_better=high< -1e-10,robust_worse=low>1e-10,
                    baseline_near_tie_fraction=float(np.mean(lo!=hi)),new_near_tie_fraction=float(np.mean(nl!=nh))))
q=pd.DataFrame(rows);q.to_csv(H/'tables/near_tie_sensitivity.csv',index=False)
pd.DataFrame(tails).to_csv(H/'tables/weighted_tail_bound.csv',index=False)
print('Maximum weighted relative tail bound',max(t['max_relative_tail_bound'] for t in tails))
print('Sensitivity rows',len(q))
print(q[(q.design=='strat500')&(q.model=='Edge-weighted')].groupby(['baseline','lambda_mut'])[['robust_better','robust_worse']].sum())
