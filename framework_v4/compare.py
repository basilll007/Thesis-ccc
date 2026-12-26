from latent import NAMES,np
from evaluate import sign,flip,holm
from pathlib import Path
import pandas as pd
import shutil,sys

def tissue(src,out):
    for f in ['estimates.csv','sections.csv']:shutil.copy2(src/f,out/f)
    dat=pd.read_csv(src/'estimates.csv',dtype={'group':str})
    t=dat[dat.valid].groupby(['axis','group','method'],as_index=False).agg(
        score=('score','mean'),scaled=('scaled','mean'),coverage=('coverage','all'),matched=('matched','sum'))
    t.to_csv(out/'tumours.csv',index=False)
    obs=[]
    for (axis,name),v in t.groupby(['axis','method']):
        obs.append(dict(axis=axis,method=name,tumours=len(v),coverage=v.coverage.sum(),receivers=v.matched.sum(),
           median=v.score.median(),positive=(v.score>0).sum(),p_sign=float(sign(v.score.to_numpy())),
           p_scaled=float(flip(v.scaled.to_numpy()))))
    table=pd.DataFrame(obs)
    test=table.method.isin(['v4','v4_R'])
    assert test.sum()==6
    table.loc[test,'holm_scaled']=holm(table.loc[test,'p_scaled'])
    table.to_csv(out/'observed.csv',index=False)

def aggregate(path,axis,indices,weighted=False):
    by={}
    for file in sorted(path.glob(axis+'__*.npz')):
        with np.load(file) as d:
            scenarios=d['scenarios'].tolist()
            ix=indices+indices[-1:] if weighted else indices
            denom=d['se'][...,ix]
            if weighted:
                w=d['weights'][...,indices]
                denom[...,:4]/=w
            parts=(d['scores'][...,ix],denom,d['valid'][...,ix])
            by.setdefault(str(d['group']),[]).append(parts)
    regular=[];normalized=[];ns=[]
    for sections in by.values():
        scores,sigma,ok=map(np.stack,zip(*sections))
        take=ok.all(-1)[:,:,None,None,None]
        count=np.maximum(1,take.sum(0))
        regular.append((scores*take).sum(0)/count)
        normalized.append((scores*take/sigma[:,:,None,None,:]).sum(0)/count)
        ns.append(take.any(0).ravel())
    return scenarios,np.stack(regular),np.stack(normalized),np.sum(ns,axis=0)

def compare(path,out,weighted=False):
    out.mkdir(exist_ok=True,parents=True)
    tissue(path,out)
    details=[];checks=[];blocks=[]
    for axis in sorted({f.stem.split('__')[0] for f in path.glob('*.npz')}):
        for endpoint,idx in [('ligand',[0,1,4,6]),('interaction',[2,3,5,7])]:
            cases,scores,norm,n=aggregate(path,axis,idx,weighted)
            print(axis,endpoint,min(n),max(n),flush=True)
            shared=(flip(norm)<=.01).mean(axis=2)
            original=(sign(scores)<=.05).mean(axis=2)
            # v2 is defined only for ligand analyses. Raw_R is the unsmoothed
            # v3 interaction comparator and is explicitly labelled separately.
            runs={'scaled':shared,'sign':original,'historical':shared.copy()}
            runs['historical'][:,:,0]=original[:,:,0]
            active=[]
            for case in cases:
                if endpoint=='ligand':
                    if case.startswith(('observed_gate','split_gate','depth_by_L')): continue
                    signal=case.startswith('ligand_')
                else: signal=case.startswith(('observed_gate','split_gate'))
                active.append((cases.index(case),case,signal))
            draws=np.random.default_rng(593).multinomial(len(n),np.ones(len(n))/len(n),5000)/len(n)
            if weighted:
                runs['precision_ablation']=shared[:,:,:4].copy()
                runs['precision_ablation'][:,:,0]=shared[:,:,4]
            for version,rates in runs.items():
                reference=rates[:,:,:3]
                v4=rates[:,:,3]
                for j in range(1 if version=='precision_ablation' else 3):
                    info=dict(axis=axis,endpoint=endpoint,test=version,reference=('v4.1' if version=='precision_ablation' else NAMES[idx[j]]))
                    diff=v4-reference[:,:,j]
                    boot=draws@diff
                    lo,hi=np.quantile(boot,[.025,.975],axis=0)
                    for i,key,signal in active:
                        details.append(dict(**info,scenario=key,signal=signal,base=reference[:,i,j].mean(),
                          v4=v4[:,i].mean(),delta=diff[:,i].mean(),lo=lo[i],hi=hi[i],
                          min_n=min(n),max_n=max(n),trials=len(n)*scores.shape[3]))
                    null=[i for i,key,signal in active if not signal]
                    p=cases.index('ligand_0.25' if endpoint=='ligand' else 'split_gate_0.25')
                    u=np.quantile(boot[:,null].max(1),.975)
                    m=v4[:,null].mean(0).max()
                    i=max(null,key=lambda i:diff[:,i].mean())
                    checks.append(dict(**info,base=reference[:,p,j].mean(),v4=v4[:,p].mean(),
                        delta=diff[:,p].mean(),lo=lo[p],hi=hi[p],worst_increase_case=cases[i],
                        max_delta=diff[:,i].mean(),upper_max=u,max_ref=reference[:,null,j].mean(0).max(),
                        max_v4=m,strict_upper_nonpositive=u<=0,strict_point_nonpositive=diff[:,i].mean()<=0,
                        min_n=min(n),max_n=max(n),passed=bool(min(n)>=(6 if version=='sign' else 8)
                        and u<.01 and m<.05 and lo[p]>0)))
                if version not in ('historical','precision_ablation'):
                    for i,key,signal in active:
                        for k,row in enumerate(rates[:,i]):
                            blocks.append(dict(axis=axis,endpoint=endpoint,test=version,scenario=key,
                                       split=k,tumours=n[k],unweighted=row[-1],**{NAMES[j]:val for j,val in zip(idx,row)}))
    for key,table in [('paired_splits',blocks),('benchmark',details),('summary',checks)]:
        pd.DataFrame(table).to_csv(out/(key+'.csv'),index=False)

if __name__=='__main__':
    compare(Path(sys.argv[1]),Path(sys.argv[2]),'--weighted' in sys.argv)
