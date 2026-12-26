"""Exact patient tests and paired bootstrap by molecule allocation."""
from model import np,METHODS
from scipy.stats import binom
from pathlib import Path
import pandas as pd
import sys,shutil

def holm(p):
    p=np.asarray(p)
    order=p.argsort()
    q=np.ones(len(p))
    q[order]=np.minimum(1,np.maximum.accumulate(p[order]*np.arange(len(p),0,-1)))
    return q

def sign(v):
    n=(v!=0).sum(axis=0)
    k=(v>0).sum(axis=0)
    return np.minimum(1.,2*binom.cdf(np.minimum(k,n-k),n,.5))

def flip(v):
    n=len(v)
    if not n: return np.ones(v.shape[1:])
    signs=1.-2*((np.arange(2**(n-1))[:,None]>>np.arange(n))&1)
    w=v.reshape(n,-1)
    parts=[]
    for start in range(0,w.shape[1],512):
        sub=w[:,start:start+512]
        parts.append((np.abs(signs@sub)>=np.abs(sub.sum(0))-1e-12).mean(0))
    return np.concatenate(parts).reshape(v.shape[1:])

def observed(path,out):
    tab=pd.read_csv(path/'estimates.csv',dtype={'group':str})
    t=tab[tab.valid].groupby(['axis','method','group'],as_index=False).agg(
        score=('score','mean'),scaled=('scaled','mean'),receivers=('receivers','sum'),coverage=('coverage','all'))
    t.to_csv(out/'tumours.csv',index=False)
    rows=[]
    for (axis,method),x in t.groupby(['axis','method']):
        rows.append(dict(axis=axis,method=method,tumours=len(x),receivers=x.receivers.sum(),
                         coverage=x.coverage.sum(),median_score=x.score.median(),positive=(x.score>0).sum(),
                         p_sign=sign(x.score.to_numpy()),p_scaled=float(flip(x.scaled.to_numpy()))))
    frame=pd.DataFrame(rows)
    mask=frame.method.isin(['EB','EB_interaction'])
    assert mask.sum()==6
    for name in ['sign','scaled']:
        frame.loc[mask,'holm_'+name]=holm(frame.loc[mask,'p_'+name])
    frame.to_csv(out/'observed.csv',index=False)

def aggregate(path,axis):
    by={}
    for f in sorted(path.glob(axis+'__*.npz')):
        with np.load(f) as d:
            scenarios=d['scenarios'].tolist()
            by.setdefault(str(d['group']),[]).append((d['scores'],d['se'],d['valid']))
    groups=[];scaled=[];valid=[]
    for sections in by.values():
        scores,se,ok=map(np.stack,zip(*sections))
        # The same evaluable sections enter both members of each contrast.
        paired=np.repeat(ok.reshape(*ok.shape[:2],2,2).all(-1),2,axis=-1)
        denom=paired.sum(0)[:,None,None,:]
        s=scores*paired[:,:,None,None,:]
        groups.append(s.sum(0)/np.maximum(denom,1))
        scaled.append((s/se[:,:,None,None,:]).sum(0)/np.maximum(denom,1))
        valid.append(denom[:,0,0,:]>0)
    return scenarios,np.stack(groups),np.stack(scaled),np.array(valid).sum(0)

def compare(path,out,fresh=False):
    records=[];checks=[];blocks=[]
    for axis in sorted({f.stem.split('__')[0] for f in path.glob('*.npz')}):
        cases,scores,scaled,n=aggregate(path,axis)
        # shape: tumour, split, scenario, noise draw, method
        print(axis,scores.shape,n.min(0),n.max(0),flush=True)
        basic=(sign(scores)<=.05).mean(axis=2)
        critical=.01 if fresh else .02
        precise=(flip(scaled)<=critical).mean(axis=2)
        versions=[('sign',basic),('scaled',precise)]
        if fresh:
            mixed=precise.copy()
            mixed[:,:,::2]=basic[:,:,::2]
            versions.extend([('combined',mixed),('test_only',np.stack([basic[:,:,0],precise[:,:,0],basic[:,:,2],precise[:,:,2]],axis=2))])
        for test,rates in versions:
            rng=np.random.default_rng(491)
            m=len(rates)
            draws=rng.multinomial(m,np.ones(m)/m,5000)/m
            for index,endpoint in [(0,'ligand'),(2,'interaction')]:
                base=rates[:,:,index]
                candidate=rates[:,:,index+1]
                diff=candidate-base
                boot=draws@diff
                low,high=np.quantile(boot,[.025,.975],axis=0)
                decoys=[]
                for i,case in enumerate(cases):
                    positive=(case.startswith('ligand_') if not index else case.startswith(('observed_gate_','split_gate_')))
                    if not index and case.startswith(('observed_gate_','split_gate_')): continue
                    if not positive: decoys.append(i)
                    info=dict(axis=axis,test=test,endpoint=endpoint,scenario=case,signal=positive)
                    records.append(dict(**info,reference=base[:,i].mean(),v3=candidate[:,i].mean(),
                                        change=diff[:,i].mean(),lo=low[i],hi=high[i],min_tumours=n[:,index].min(),
                                        max_tumours=n[:,index].max(),trials=scores.shape[1]*scores.shape[3]))
                    for k in range(m):
                        blocks.append(dict(**info,split=k,reference=base[k,i],v3=candidate[k,i]))
                bound=np.quantile(boot[:,decoys].max(1),.975)
                worst=max(decoys,key=lambda i:diff[:,i].mean())
                maximum=candidate[:,decoys].mean(0).max()
                primary='split_gate_0.25' if index else 'ligand_0.25'
                p=cases.index(primary)
                checks.append(dict(axis=axis,test=test,endpoint=endpoint,primary=primary,
                    reference=base[:,p].mean(),v3=candidate[:,p].mean(),change=diff[:,p].mean(),
                    lo=low[p],hi=high[p],worst_decoy=cases[worst],max_increase=diff[:,worst].mean(),
                    upper_max_increase=bound,max_v3_fpr=maximum,
                    passed=bool(low[p]>0 and bound<.01 and maximum<.05 and n[:,index].min()>=(8 if fresh and test!="sign" else 6))))
    for name,rows in [('benchmark',records),('paired_splits',blocks),('comparison',checks)]:
        pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False)

if __name__=='__main__':
    path,out=map(Path,sys.argv[1:3])
    out.mkdir(parents=True,exist_ok=True)
    for file in ['sections.csv','estimates.csv']: shutil.copy2(path/file,out/file)
    observed(path,out)
    compare(path,out,"--fresh" in sys.argv)
