"""Run the three scoped PDAC comparisons, calibration and sensitivity analyses."""
from contrast import np,prepare,z,p_sign,holm
from pdac import AXES,extract
from pathlib import Path
import argparse,sys,platform,hashlib,json,time
import pandas as pd
from scipy.stats import binom,binomtest
import scipy,h5py

DECOYS={'noise','count','mass','spill','rival','alternative','gradient','depth','nonlinear_mix','regional','fine','outer','own_ligand','single_marker','offset_ring','distal_curve'}

def flip(v):
    # Exact two-sided sign-flip test. Fix the first sign by symmetry.
    n=len(v)
    if n==0: return np.ones(v.shape[1:])
    signs=1.-2*((np.arange(2**(n-1))[:,None]>>np.arange(n))&1)
    w=v.reshape(n,-1)
    t=np.abs(w.sum(0))
    return (np.abs(signs@w)>=t-1e-12).mean(0).reshape(v.shape[1:])

def simulate(d,rng,reps):
    # For a Gaussian null, projected independent cell noise and shared tile
    # shocks have an exact joint low-dimensional normal distribution.
    w=np.stack([d['raw'],d['adjusted'],d['half']])/len(d['raw'])
    def aggregate(g):
        return np.stack([np.bincount(g,weights=v) for v in w])
    fine=aggregate(d['fine'])
    cov=.75*w@w.T+.25*fine@fine.T
    noise=rng.multivariate_normal(np.zeros(3),cov,size=reps)
    tests={'noise':noise}
    for k in ('count','mass','spill','rival','alternative','gradient','depth','outer','own_ligand','single_marker','offset_ring','distal_curve'):
        tests[k]=noise+.25*(w@z(d[k]))
    tests['nonlinear_mix']=noise+.25*(w@z(z(d['spill'])*z(d['mass'])))
    for k in ('regional','fine'):
        h=aggregate(d[k])
        tests[k]=noise+.25*rng.standard_normal((reps,h.shape[1]))@h.T
    for effect in (.05,.15,.25,.35,.50,.75,1.):
        tests[f'ligand_{effect}']=noise+effect*(w@z(d['ligand']))
        # Restrict this challenge to the estimator that observes only A.
        tests[f'other_half_{effect}']=noise+effect*(w@z(d['hidden']))
    return tests

def repeated(d,seed,reps):
    if reps%len(d['halves']): raise ValueError('Use a multiple of ten trials')
    runs=[simulate(dict(d,half=left,hidden=right),np.random.default_rng(seed+10000*i),reps//len(d['halves']))
          for i,(left,right) in enumerate(d['halves'])]
    return {k:np.vstack([run[k] for run in runs]) for k in runs[0]}

def calibration(pool,reps):
    rows=[]
    for name,by_patient in pool.items():
        n=len(by_patient)
        if not n: continue
        for case in next(iter(by_patient.values()))[0]:
            vals=np.stack([np.mean([s[case] for s in sections],axis=0) for sections in by_patient.values()])
            pos=(vals>0).sum(axis=0)
            p=np.minimum(1,2*binom.cdf(np.minimum(pos,n-pos),n,.5))
            for test,probs in [('sign',p),('flip',flip(vals))]:
              for j,method in enumerate(['unadjusted','local_adjusted','local_half']):
                if case.startswith('other_half_') and method!='local_half': continue
                calls=(probs[:,j]<=.05)
                blocks=calls.reshape(10,-1).mean(axis=1)
                hits=int(calls.sum())
                ci=binomtest(hits,reps).proportion_ci()
                rows.append(dict(axis=name,test=test,method=method,scenario=case,tumours=n,trials=reps,
                                 split_min=blocks.min(),split_max=blocks.max(),rejections=hits,rate=hits/reps,lo=ci.low,hi=ci.high))
    return pd.DataFrame(rows)

def summarise(sec):
    ok=sec.dropna(subset=['partial_r'])
    tum=ok.groupby(['setting','axis','group'],as_index=False).agg(
        score=('score','mean'),partial_r=('partial_r','mean'),naive_r=('naive_r','mean'),split_r=('split_r','mean'),
        matched=('matched','sum'),sections=('partial_r','size'))
    rows=[]
    for (setting,axis),allsec in sec.groupby(['setting','axis']):
        t=tum[(tum.axis==axis)&(tum.setting==setting)]
        v=t.partial_r.to_numpy()
        cov=allsec[allsec.partial_r.notna()]
        good=(cov.ligand_fold>=2)&(cov.min_receptor_fold>=2)&(cov.n_readouts_2x>=2)
        passing=cov.assign(ok=good).groupby('group').ok.all().sum()
        rows.append(dict(setting=setting,axis=axis,tumours=len(t),sections=len(cov),matched=t.matched.sum(),
                      positive=int((v>0).sum()),median_r=t.partial_r.median(),median_unadjusted=t.naive_r.median(),
                      median_split_r=t.split_r.median(),coverage_tumours=passing,p=p_sign(t.score),flip_p=float(flip(t.score.to_numpy()))))
    summary=pd.DataFrame(rows)
    summary['holm']=summary.groupby('setting').p.transform(holm)
    summary['flip_holm']=summary.groupby('setting').flip_p.transform(holm)
    return tum,summary

def decide(row,cal,test):
    cal=cal[cal.test==test]
    issues=[]
    if row.tumours<6: issues.append('significance unreachable at this sample size')
    if row.tumours<8: issues.append('few tumours')
    if row.coverage_tumours<min(8,row.tumours): issues.append('limited probe coverage')
    if not row.median_split_r>=.10: issues.append('weak split agreement')
    subset=cal[(cal.axis==row.axis)&(cal.method=='local_adjusted')]
    half=cal[(cal.axis==row.axis)&(cal.method=='local_half')]
    decoys=subset[~subset.scenario.str.startswith(('ligand_','other_half_'))]
    if set(decoys.scenario)!=DECOYS or decoys.hi.max()>.10: issues.append('decoy calibration')
    half_decoys=half[half.scenario.isin(DECOYS)]
    if set(half_decoys.scenario)!=DECOYS or half_decoys.hi.max()>.10: issues.append('split decoy calibration')
    if not (len(half) and half.loc[half.scenario=='other_half_0.25','lo'].min()>=.80):
        issues.append('limited half-split sensitivity')
    if issues: return 'INCONCLUSIVE | '+', '.join(issues)
    if (row.holm if test=='sign' else row.flip_holm)>.05: return 'NO DETECTED ASSOCIATION'
    return 'EXPLORATORY ASSOCIATION'

def run(cache,out,reps=500,rings=True):
    start=time.time()
    out.mkdir(exist_ok=True,parents=True)
    files=sorted(cache.glob('*.npz'))
    if len(files)!=16: raise ValueError('Expected 16 extracted PDAC sections in a dedicated cache')
    logs=[]
    pool={a[0]:{} for a in AXES}
    for i,path in enumerate(files):
        with np.load(path) as f: d=dict(f)
        for j,axis in enumerate(AXES):
            seed=7281+100*i+j
            for setting,opt in [('primary',{}),('shift60',dict(shift=60)),('guard24',dict(guard=24.2)),
                                ('radius30',dict(radius=30))]:
                row,design=prepare(d,axis,seed,rings=rings,splits=10 if setting=="primary" else 1,**opt)
                logs.append(dict(section=path.stem,setting=setting,**row))
                if setting=='primary' and design is not None:
                    sim=repeated(design,seed+317000,reps)
                    pool[axis[0]].setdefault(row['group'],[]).append(sim)
        print(path.stem,round(time.time()-start,1),flush=True)
    sec=pd.DataFrame(logs)
    sec.to_csv(out/'sections.csv',index=False)
    cal=calibration(pool,reps)
    tum,summary=summarise(sec)
    limits=[]
    for (axis,test),table in cal.groupby(['axis','test']):
        for prefix,method in [('ligand_','local_adjusted'),('other_half_','local_half')]:
            mask=(table.method==method)&table.scenario.str.startswith(prefix)
            pos=table[mask].copy()
            pos['effect']=pos.scenario.str.removeprefix(prefix).astype(float)
            detected=pos.loc[pos.lo>=.80,'effect']
            limits.append(dict(axis=axis,test=test,method=method,
                               first_grid_effect_lower_bound_80=detected.min() if len(detected) else 'unreached',
                               largest_decoy_upper_bound=table.loc[(table.method==method)&table.scenario.isin(DECOYS),'hi'].max()))
    pd.DataFrame(limits).to_csv(out/'sensitivity.csv',index=False)
    summary['interpretation']=[decide(r,cal,"sign") if r.setting=='primary' else 'sensitivity only' for r in summary.itertuples()]
    summary['exploratory_flip']=[decide(r,cal,"flip") if r.setting=='primary' else 'sensitivity only' for r in summary.itertuples()]
    for fn,table in [('tumours',tum),('summary',summary),('calibration',cal)]:
        table.to_csv(out/(fn+'.csv'),index=False)
    meta=dict(rings=rings,seed=7281,splits=10,reps=reps,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
              pandas=pd.__version__,h5py=h5py.__version__,elapsed_seconds=time.time()-start,
              files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in Path(__file__).parent.glob('*.py')})
    (out/'run.json').write_text(json.dumps(meta,indent=2))
    print(summary[summary.setting=='primary'].to_string(index=False))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache',type=Path,required=True)
    ap.add_argument('--raw',type=Path,help='Original PDAC-SMI H5AD. Omit to reuse a prepared cache.')
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--reps',type=int,default=500)
    ap.add_argument('--baseline',action='store_true',help='Omit distal rings for the initial comparison')
    args=ap.parse_args()
    if args.raw: extract(args.raw,args.cache)
    run(args.cache,args.out,args.reps,not args.baseline)
