from model import np,build,score_design,trials,METHODS
from design import prepare
from pdac import AXES,extract
import pandas as pd
from pathlib import Path
import argparse

def run(cache,out,seed=981733,splits=30,reps=100):
    out.mkdir(exist_ok=True,parents=True)
    files=sorted(cache.glob('*.npz'))
    if len(files)!=16: raise ValueError('Expected the 16 PDAC sections')
    records=[]
    estimates=[]
    for i,path in enumerate(files):
        with np.load(path) as f: data=dict(f)
        for j,axis in enumerate(AXES):
            detail,d=prepare(data,axis,7281+i*100+j)
            records.append(dict(section=path.stem,**detail))
            if d is None: continue
            v,valid,confidence=build(d,d['source'],d['receptor'],1.)
            v[0]=d['full'] # Original v2 full-data reference.
            obs,norm=score_design(d,v,d['observed'])
            for k,name in enumerate(METHODS):
                estimates.append(dict(section=path.stem,axis=axis[0],group=detail['group'],method=name,
                               receivers=v.shape[1],valid=valid[k],score=obs[k],scaled=norm[k],
                               source_data_weight=confidence,coverage=(detail['ligand_fold']>=2 and
                               detail['min_receptor_fold']>=2 and detail['n_readouts_2x']>=2)))
            scores=[];errors=[];mask=[]
            for split in range(splits):
                rng1,rng2=[np.random.default_rng(s) for s in np.random.SeedSequence([seed,i,j,split]).spawn(2)]
                res,se,ok,_=trials(d,rng1,rng2,reps)
                scores.append(np.stack(list(res.values())))
                errors.append(se)
                mask.append(ok)
            np.savez(out/(axis[0]+'__'+path.stem+'.npz'),axis=axis[0],group=detail['group'],
                     scenarios=list(res),scores=scores,se=errors,valid=mask)
        print(path.stem,flush=True)
    pd.DataFrame(records).to_csv(out/'sections.csv',index=False)
    pd.DataFrame(estimates).to_csv(out/'estimates.csv',index=False)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--raw',type=Path)
    ap.add_argument('--cache',type=Path,required=True)
    ap.add_argument('--work',type=Path,required=True)
    args=ap.parse_args()
    if args.raw: extract(args.raw,args.cache)
    run(args.cache,args.work)

