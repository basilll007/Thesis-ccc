from latent import all_models,NAMES
from model import np,gate,z,projected_covariance,score_design
from design import prepare
from pdac import AXES
from pathlib import Path
import pandas as pd
import argparse,time

def weights(diag,se):
    w=np.ones(len(se))
    for j in [4,6]:
        w[j]=np.sqrt(diag[(j-4)//2]['info_ligand']/se[j])
        w[j+1]=np.sqrt(diag[(j-4)//2]['info_interaction']/se[j+1])
    return w

def trials(d,rng,noise_rng,reps,weighted=False):
    # Measurements available to the fitted model are restricted to A.
    a=rng.binomial(d['source'],.5)
    ra=rng.binomial(d['receptor'],.5)
    v,ok,conf=all_models(d,a,ra,.5)
    x=d['W']@(200*(d['source']-a)/d['source_den'])
    r=gate(ra,d['receptor_den'],.5)
    rb=gate(d['receptor']-ra,d['receptor_den'],.5)
    c=d['base']
    dec={'noise':np.zeros_like(x),'count':d['near_count'],'mass':c[0],'spill':c[6],
         'rival':c[9],'alternative':c[10],'gradient':d['gradient'],'depth':c[4],
         'outer':d['far'],'own_ligand':d['own'],'single_marker':d['single'],
         'offset_ring':d['offset'],'distal_curve':d['curve'],'nonlinear_mix':z(c[0])*z(c[6]),
         'depth_by_R':z(c[4])*z(r),'depth_by_L':z(c[4])*z(x),'receptor':r,'hidden_receptor':rb,'count_by_R':z(d['near_count'])*z(r),
         'distal_by_R':z(d['far'])*z(r),'spill_by_R':z(c[6])*z(r)}
    # Common Gaussian response draws yield a joint paired comparison.
    cov=projected_covariance(v,d['fine'])
    se=np.sqrt(np.maximum(cov.diagonal(),1e-20))
    noise=noise_rng.multivariate_normal(np.zeros(len(v)),cov,size=reps)
    w=v/len(x)
    result={k:noise+.25*(w@z(val)) for k,val in dec.items()}
    for k in ('regional','fine'):
        h=np.stack([np.bincount(d[k],weights=row) for row in w])
        result[k]=noise+.25*noise_rng.standard_normal((reps,h.shape[1]))@h.T
    # Gate is nonnegative. The interaction tests differential response, above
    # the main effects. Also challenge it with a purely additive dose.
    for label,driver in [('ligand',x),('observed_gate',x*r),('split_gate',x*rb)]:
        for delta in (.10,.25,.50):
            result[f'{label}_{delta:.2f}']=noise+delta*(w@z(driver))
    return result,se,ok,weights(conf,se) if weighted else np.ones(len(se))

def run(cache,out,seed=627804,splits=50,reps=100,weighted=False):
    out.mkdir(exist_ok=True,parents=True)
    tables=[]; records=[]
    start=time.time()
    files=sorted(cache.glob('*.npz'))
    if len(files)!=16: raise ValueError('Expected 16 original sections')
    for i,path in enumerate(files):
        with np.load(path) as f: data=dict(f)
        for j,axis in enumerate(AXES):
            row,d=prepare(data,axis,7281+100*i+j)
            tables.append(dict(section=path.stem,**row))
            if d is None: continue
            v,valid,diag=all_models(d,d['source'],d['receptor'],1.)
            scores,norm=score_design(d,v,d['observed'])
            if weighted:
                norm*=weights(diag,np.sqrt(np.maximum(projected_covariance(v,d['fine']).diagonal(),1e-20)))
            for k,name in enumerate(NAMES):
                records.append(dict(section=path.stem,axis=axis[0],group=row['group'],method=name,
                       score=scores[k],scaled=norm[k],valid=valid[k],matched=len(d['observed']),
                       coverage=row['ligand_fold']>=2 and row['min_receptor_fold']>=2 and row['n_readouts_2x']>=2,
                       **(diag[(k-4)//2] if k>=4 else {})))
            sim=[];se=[];mask=[];ws=[]
            for split in range(splits):
                r1,r2=[np.random.default_rng(s) for s in np.random.SeedSequence([seed,i,j,split]).spawn(2)]
                result,sigma,ok,w=trials(d,r1,r2,reps,weighted)
                ws.append(w)
                sim.append(np.stack(list(result.values())))
                se.append(sigma);mask.append(ok)
            np.savez(out/(axis[0]+'__'+path.stem+'.npz'),group=row['group'],scenarios=list(result),
                    scores=sim,se=se,valid=mask,weights=ws)
        print(path.stem,round(time.time()-start,1),flush=True)
    pd.DataFrame(records).to_csv(out/'estimates.csv',index=False)
    pd.DataFrame(tables).to_csv(out/'sections.csv',index=False)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache',type=Path,default=Path('work/cache'))
    ap.add_argument('--out',type=Path,default=Path('work/sim'))
    ap.add_argument('--seed',type=int,default=627804)
    ap.add_argument('--splits',type=int,default=50)
    args=ap.parse_args()
    run(args.cache,args.out,args.seed,args.splits)
