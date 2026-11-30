#!/usr/bin/env python3
"""All-path edge-specific arrival densities; new outputs only, frozen thesis pairs."""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
from pathlib import Path
import json,time,math,argparse,hashlib
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
import pandas as pd
from scipy.special import gammaln,gammainc,gammaincc,logsumexp
from scipy.stats import poisson,spearmanr,pearsonr
from scipy.linalg import expm
from scipy.integrate import quad
from numba import njit

H=Path(__file__).resolve().parent
ROOT=H.parents[1]
DATA=ROOT/'07_thesis/fixed_calendar_windows_20260827/data/fixed_window_pair_predictions.csv.gz'
DESIGN=ROOT/'02_simulation/mobility_design_v8.json'
BETA=.5;KMAX=651;TERMS=64
for sub in ['input','pairs','tables','audit','report','figures','logs']:(H/sub).mkdir(exist_ok=True)

@njit(cache=True)
def log_moments(P,beta,lam,degree,kmax,weighted):
    """Positive Taylor recurrence for [E(lam-lam*z)^k] coefficient of z^N.
    E_ij(s)=a_ij*r_ij/(s+r_ij). No route enumeration, Monte Carlo or eigen subtraction.
    Returns log coefficient, before multiplying lam / PoissonCDF(N;lam*delta).
    """
    n=P.shape[0]
    rate=beta*P;t=lam/(lam+rate)
    b=rate/(lam+rate)
    if weighted:b=b*P
    prev=np.zeros((degree+1,n,n))
    for i in range(n):prev[0,i,i]=1.
    result=np.empty((kmax,degree+1,n,n))
    offset=0.
    for k in range(kmax):
        out=np.zeros_like(prev);edge=np.zeros((n,n,n))
        biggest=0.
        for d in range(degree+1):
            for a in range(n):
                for j in range(n):
                    v=0.
                    for i in range(n):
                        x=t[i,j]*edge[a,i,j]+b[i,j]*prev[d,a,i]
                        edge[a,i,j]=x;v+=x
                    out[d,a,j]=v
                    if v>biggest:biggest=v
        offset+=np.log(biggest)
        for d in range(degree+1):
            for a in range(n):
                for j in range(n):
                    val=out[d,a,j]/biggest
                    out[d,a,j]=val
                    result[k,d,a,j]=np.log(val)+offset if val>0 else -np.inf
        prev=out
    return result

@njit(cache=True)
def lower_coefficients(P,beta,terms,weighted):
    """g_k(T)=exp(-nu*T) sum_n (nu*T)^n/n! D[n,k-1,A,B]."""
    n=P.shape[0];r=beta*P;nu=np.max(r)
    a=P.copy() if weighted else np.ones_like(P)
    current=np.zeros((terms,n,n,n))
    for start in range(n):
        for j in range(n):current[0,start,start,j]=a[start,j]
    D=np.zeros((terms,terms,n,n))
    for step in range(terms):
        nxt=np.zeros_like(current)
        for q in range(step+1):
            for start in range(n):
                for j in range(n):
                    flow=0.
                    for i in range(n):
                        x=current[q,start,i,j]
                        flow+=x*r[i,j]
                        nxt[q,start,i,j]+=x*(1.-r[i,j]/nu)
                    D[step,q,start,j]=flow
                    if q+1<terms:
                        for dest in range(n):nxt[q+1,start,j,dest]+=flow/nu*a[j,dest]
        current=nxt
    return D,nu

def lower_weights(N,delta,lam,nu,terms):
    N=np.asarray(N)[:,None];delta=np.asarray(delta)[:,None];steps=np.arange(terms)[None,:]
    logc=N*np.log(lam)+steps*np.log(nu)+gammaln(N+steps+1)-gammaln(N+1)-gammaln(steps+1)-(N+steps+1)*np.log(lam+nu)
    return np.exp(logc)*gammainc(N+steps+1,(lam+nu)*delta)

def scores(lm,D,nu,N,delta,A,B,lam):
    N=np.asarray(N,dtype=int);A=np.asarray(A,dtype=int);B=np.asarray(B,dtype=int)
    result=lm[:,N,A,B].T.copy()
    limit=min(result.shape[1],D.shape[1]);ratio_max=0.
    coeff=lower_weights(N,delta,lam,nu,D.shape[0])
    for a,b in sorted(set(zip(A,B))):
        ix=np.where((A==a)&(B==b))[0]
        correction=coeff[ix]@D[:,:limit,a,b]
        with np.errstate(divide='ignore',under='ignore'):
            ratio=np.exp(np.log(correction)-result[ix,:limit])
        if ratio.size:ratio_max=max(ratio_max,float(np.max(ratio)))
        if np.any(~np.isfinite(ratio)) or np.any(ratio>=1) or np.any(ratio<0):
            raise ArithmeticError(f'Invalid lower-tail correction {ratio_max}')
        result[ix,:limit]+=np.log1p(-ratio)
    result+=np.log(lam)-poisson.logcdf(N,lam*np.asarray(delta))[:,None]
    if not np.isfinite(result).all():raise ArithmeticError('Non-finite score; do not silently select first k')
    return result,ratio_max

def v0_log(N,delta,lam,beta,kmax):
    m=np.arange(kmax);N=np.asarray(N)[:,None];delta=np.asarray(delta)[:,None]
    shape=N+m+1
    with np.errstate(divide='ignore'):
        return ((N+1)*np.log(lam)+m*np.log(beta)-gammaln(N+1)-gammaln(m+1)+gammaln(shape)-shape*np.log(lam+beta)+np.log(gammaincc(shape,(lam+beta)*delta))-poisson.logcdf(N,lam*delta))

def summarize(logs):
    k=np.argmax(logs,axis=1)+1;peak=logs[np.arange(len(logs)),k-1]
    w=np.exp(logs-peak[:,None]);w/=w.sum(axis=1)[:,None]
    near=logs>=peak[:,None]-1e-10
    return dict(pred=k,mean_grid=w@np.arange(1,logs.shape[1]+1),log_peak=peak,
                last10_weight=w[:,-10:].sum(axis=1),ties=(logs==peak[:,None]).sum(axis=1),
                near_ties=near.sum(axis=1),pred_near_min=near.argmax(axis=1)+1,
                pred_near_max=logs.shape[1]-near[:,::-1].argmax(axis=1),
                pred_grid100=np.argmax(logs[:,:100],axis=1)+1,
                pred_grid300=np.argmax(logs[:,:300],axis=1)+1)

def prepare():
    cols=['mobility_id','run_id','window','design','pair_id','lambda_mut','true_K','delta','N_snp','city_A','city_B','same_city','pred_K_v0_unbounded','pred_K_v1_unbounded','pop_arm','n_cities','level','rep']
    d=pd.read_csv(DATA,usecols=cols)
    assert len(d)==1520152 and d.run_id.nunique()==60 and not d.isna().any().any()
    for mid,z in d.groupby('mobility_id',sort=True):
        p=H/'input'/f'{mid}.pkl'
        if not p.exists():z.reset_index(drop=True).to_pickle(p)
    manifest={'source':str(DATA),'source_sha256':hashlib.sha256(DATA.read_bytes()).hexdigest(),
        'matrix_source':str(DESIGN),'matrix_sha256':hashlib.sha256(DESIGN.read_bytes()).hexdigest(),
        'rows':len(d),'runs':d.run_id.nunique(),'counts':d.design.value_counts().to_dict(),
        'beta':BETA,'kmax':KMAX,'note':'same frozen SNP, delta, cities and predictions; no simulation rerun'}
    (H/'audit/input_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2))
    print(manifest,flush=True)

def reference_path(P,a,b,k,T,weighted):
    import itertools
    ans=0.
    for middle in itertools.product(range(len(P)),repeat=k-1):
        path=[a,*middle,b];r=np.array([BETA*P[i,j] for i,j in zip(path[:-1],path[1:])])
        Q=np.diag(-r)
        if k>1:Q+=np.diag(r[:-1],1)
        w=np.prod([P[i,j] for i,j in zip(path[:-1],path[1:])]) if weighted else 1.
        ans+=w*expm(Q*T)[0,-1]*r[-1]
    return ans

def tests():
    rows=[]
    for P,name in [(np.array([[.8,.2],[.3,.7]]),'different'),(np.full((2,2),.5),'repeated'),(np.ones((1,1)),'one_city')]:
        a=0;b=len(P)-1
        for weighted in [False,True]:
            for N,de,lam in [(0,0.,.05),(3,1.2,.2),(10,4.99,1.)]:
                lm=log_moments(P,BETA,lam,N,4,weighted);D,nu=lower_coefficients(P,BETA,64,weighted)
                got,_=scores(lm,D,nu,[N],[de],[a],[b],lam)
                for k in [1,2,3]:
                    f=lambda T: np.exp((N+1)*np.log(lam)+N*np.log(T)-lam*T-gammaln(N+1)-poisson.logcdf(N,lam*de))*reference_path(P,a,b,k,T,weighted)
                    ref=quad(f,de,np.inf,epsabs=1e-11,epsrel=1e-10,limit=200)[0]
                    val=np.exp(got[0,k-1]);err=abs(val-ref)/ref
                    rows.append(dict(matrix=name,weighted=weighted,N=N,delta=de,k=k,value=val,reference=ref,relative_error=err))
                    assert err<2e-8,(name,weighted,N,k,err)
    # Uniform closed form checks all k including 651; raw can exceed floating exponent range.
    uniform_errors=[]
    for n in [1,4,16]:
        P=np.full((n,n),1/n);N=3;lam=.05;de=4.99
        for weighted in [False,True]:
            lm=log_moments(P,BETA,lam,N,KMAX,weighted);D,nu=lower_coefficients(P,BETA,TERMS,weighted)
            s,_=scores(lm,D,nu,[N],[de],[0],[n-1],lam)
            target=v0_log([N],[de],lam,BETA/n,KMAX)[0]+np.log(BETA/n)
            target+=-np.log(n) if weighted else np.arange(KMAX)*np.log(n)
            err=float(np.max(np.abs(s[0]-target)));uniform_errors.append(dict(n=n,weighted=weighted,max_log_error=err))
            assert err<2e-9,err
    pd.DataFrame(rows).to_csv(H/'audit/independent_path_integral_tests.csv',index=False)
    (H/'audit/tests.json').write_text(json.dumps({'path_tests':len(rows),'max_path_relative_error':max(x['relative_error'] for x in rows),'uniform':uniform_errors},indent=2))
    print('TESTS PASS',max(x['relative_error'] for x in rows),flush=True)

def one_matrix(mid):
    start=time.time();out=H/'pairs'/f'{mid}.csv.gz';done=H/'audit'/f'{mid}.json'
    if out.exists() and done.exists():return json.loads(done.read_text())
    design=json.loads(DESIGN.read_text())[mid];M=np.array(design['M']);C=M@M.T;P=C/C.sum(axis=1)[:,None]
    d=pd.read_pickle(H/'input'/f'{mid}.pkl');audits=[];examples=[];baseline_ties=[]
    ppower=np.stack([np.linalg.matrix_power(P,k) for k in range(1,KMAX+1)])
    for weighted,label in [(False,'edge_raw'),(True,'edge_weighted')]:
        D,nu=lower_coefficients(P,BETA,TERMS,weighted)
        for lam,z in d.groupby('lambda_mut'):
            deg=int(z.N_snp.max());lm=log_moments(P,BETA,float(lam),deg,KMAX,weighted)
            rate=BETA*P;E=rate/(float(lam)+rate)*(P if weighted else 1.)
            radius=float(max(abs(np.linalg.eigvals(E))))
            for key in ['pred','mean_grid','log_peak','last10_weight','ties','near_ties','pred_near_min','pred_near_max','pred_grid100','pred_grid300']:
                if f'{label}_{key}' not in d:d[f'{label}_{key}']=np.nan
            maxratio=0.
            for st in range(0,len(z),1024):
                b=z.iloc[st:st+1024];A=b.city_A.to_numpy(dtype=int)-1;B=b.city_B.to_numpy(dtype=int)-1
                s,rr=scores(lm,D,nu,b.N_snp,b.delta,A,B,float(lam));maxratio=max(maxratio,rr)
                for key,vals in summarize(s).items():d.loc[b.index,f'{label}_{key}']=vals
            # Independent baseline reproduction and larger uniformization truncation at stress rows.
            ix=np.unique(np.r_[np.linspace(0,len(z)-1,12,dtype=int),np.argmax(z.N_snp),np.argmax(z.delta)])
            b=z.iloc[ix];A=b.city_A.to_numpy(dtype=int)-1;B=b.city_B.to_numpy(dtype=int)-1
            ss,_=scores(lm,D,nu,b.N_snp,b.delta,A,B,float(lam))
            D80,nu80=lower_coefficients(P,BETA,80,weighted)
            ss80,_=scores(lm,D80,nu80,b.N_snp,b.delta,A,B,float(lam))
            precision=float(np.max(abs(ss-ss80)))
            assert precision<2e-8,(mid,label,lam,precision)
            s0=v0_log(b.N_snp,b.delta,float(lam),BETA,KMAX)
            s1=s0+np.log(ppower[:,A,B].T)
            mismatch0=int(np.sum(np.argmax(s0,axis=1)+1!=b.pred_K_v0_unbounded))
            mismatch1=int(np.sum(np.argmax(s1,axis=1)+1!=b.pred_K_v1_unbounded))
            for model,ls,original in [('V0',s0,b.pred_K_v0_unbounded),('V1',s1,b.pred_K_v1_unbounded)]:
                calc=ls.argmax(axis=1)+1
                for j in np.where(calc!=original.to_numpy())[0]:
                    old=int(original.iloc[j]);gap=float(ls[j].max()-ls[j,old-1])
                    baseline_ties.append(dict(mobility_id=mid,lambda_mut=lam,model=model,record_index=int(b.index[j]),frozen_pred=old,check_pred=int(calc[j]),log_gap=gap))
                    if gap>1e-10:raise AssertionError(('Non-tie frozen baseline differs',mid,lam,model,gap))
            d.loc[z.index,f'{label}_series_radius']=radius
            for row,k in enumerate(b.index[:2]):
                examples.extend(dict(mobility_id=mid,model=label,lambda_mut=float(lam),record_index=int(k),k=kk+1,log_score=float(v)) for kk,v in enumerate(ss[row]))
            audits.append(dict(model=label,lambda_mut=float(lam),max_snp=deg,rows=len(z),series_radius=radius,
                infinite_sum_converges=radius<1,lower_tail_max_ratio=maxratio,truncation64_vs80_max_log_error=precision,
                baseline_checked=len(b),baseline_near_tie_mismatches=mismatch0+mismatch1,baseline_non_tie_mismatches=0))
            print(f'{mid} {label} lambda={lam} rows={len(z)} rho={radius:.5f} done ({time.time()-start:.1f}s)',flush=True)
    for name in d.columns:
        if name.endswith(('_pred','_ties','_pred_grid100','_pred_grid300','_pred_near_min','_pred_near_max')):d[name]=d[name].astype(int)
    assert not d.isna().any().any()
    d.to_csv(out,index=False,compression='gzip')
    pd.DataFrame(examples).to_csv(H/'audit'/f'{mid}_example_scores.csv.gz',index=False,compression='gzip')
    pd.DataFrame(baseline_ties).to_csv(H/'audit'/f'{mid}_baseline_near_ties.csv',index=False)
    info=dict(mobility_id=mid,rows=len(d),seconds=time.time()-start,audits=audits)
    done.write_text(json.dumps(info,indent=2));return info

def metrics_table():
    results=[];kmasks=[]
    group=['run_id','mobility_id','pop_arm','n_cities','level','rep','window','design','lambda_mut']
    maps={'V0':'pred_K_v0_unbounded','V1':'pred_K_v1_unbounded','Edge-raw':'edge_raw_pred','Edge-weighted':'edge_weighted_pred'}
    for p in sorted((H/'pairs').glob('*.csv.gz')):
        d=pd.read_csv(p)
        for keys,z in d.groupby(group,sort=False):
            common=dict(zip(group,keys));t=z.true_K.to_numpy()
            for model,col in maps.items():
                pred=z[col].to_numpy();err=pred-t
                row=dict(**common,model=model,n=len(z),MAE=float(np.mean(abs(err))),RMSE=float(np.sqrt(np.mean(err**2))),bias=float(err.mean()),
                    exact=float(np.mean(err==0)),within1=float(np.mean(abs(err)<=1)),within2=float(np.mean(abs(err)<=2)),
                    pearson=float(pearsonr(t,pred).statistic) if np.std(pred)>0 and np.std(t)>0 else np.nan,
                    spearman=float(spearmanr(t,pred).statistic) if np.std(pred)>0 and np.std(t)>0 else np.nan,
                    pred1=float(np.mean(pred==1)),pred651=float(np.mean(pred==KMAX)),pred_mean=float(pred.mean()),pred_min=int(pred.min()),pred_max=int(pred.max()))
                if model.startswith('Edge'):
                    label='edge_raw' if model=='Edge-raw' else 'edge_weighted'
                    row['series_radius']=float(z[f'{label}_series_radius'].iloc[0]);row['infinite_sum_converges']=row['series_radius']<1
                    row['grid100_change']=float(np.mean(z[f'{label}_pred_grid100']!=pred));row['grid300_change']=float(np.mean(z[f'{label}_pred_grid300']!=pred))
                    row['mean_last10_weight']=float(z[f'{label}_last10_weight'].mean());row['ties_gt1']=float(np.mean(z[f'{label}_ties']>1))
                    row['near_ties_gt1']=float(np.mean(z[f'{label}_near_ties']>1))
                    row['MAE_near_min']=float(np.mean(abs(z[f'{label}_pred_near_min'].to_numpy()-t)))
                    row['MAE_near_max']=float(np.mean(abs(z[f'{label}_pred_near_max'].to_numpy()-t)))
                results.append(row)
                for k in range(1,11):
                    mask=t==k
                    if mask.any():kmasks.append(dict(**common,model=model,true_K=k,n=int(mask.sum()),MAE=float(np.mean(abs(err[mask]))),exact=float(np.mean(err[mask]==0)),pred_mean=float(pred[mask].mean())))
    q=pd.DataFrame(results)
    for model in ['V0','V1']:
        base=q[q.model==model][group+['MAE']].rename(columns={'MAE':f'MAE_{model}'})
        q=q.merge(base,on=group,validate='many_to_one')
    q['delta_MAE_vs_V0']=q.MAE-q.MAE_V0;q['delta_MAE_vs_V1']=q.MAE-q.MAE_V1
    q.to_csv(H/'tables/all_scenario_metrics.csv',index=False)
    pd.DataFrame(kmasks).to_csv(H/'tables/all_scenario_trueK_metrics.csv',index=False)
    print('metrics',q.shape,flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['prepare','test','run','metrics']);ap.add_argument('--workers',type=int,default=4);ap.add_argument('--matrix');args=ap.parse_args()
    if args.mode=='prepare':prepare()
    elif args.mode=='test':tests()
    elif args.mode=='metrics':metrics_table()
    else:
        ids=[args.matrix] if args.matrix else sorted(json.loads(DESIGN.read_text()))
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            fut={ex.submit(one_matrix,mid):mid for mid in ids}
            for f in as_completed(fut):
                result=f.result();print('COMPLETE',result['mobility_id'],result['seconds'],flush=True)
