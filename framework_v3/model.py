"""Noise-aware ligand and receptor contrasts on the v2 matched population."""
from design import np,z,within,orthogonal

METHODS=('v2','EB','raw_interaction','EB_interaction')

def shrink(count,depth,fraction=1.):
    """Poisson observation with depth offset and a section-level gamma prior."""
    d=np.asarray(depth,float)*fraction
    c=np.asarray(count,float)
    if np.any(d<=0) or np.any(c<0): raise ValueError('Invalid depth or count')
    mu=c.sum()/d.sum()
    if mu==0: return np.zeros_like(c),0.
    # E[(count-d*mu)^2-count] = d^2 Var(rate), conditional on d.
    variance=max(0.,np.sum((c-d*mu)**2-c)/np.dot(d,d))
    prior_depth=mu/max(variance,1e-15)
    confidence=d/(d+prior_depth)
    return (c+prior_depth*mu)/(d+prior_depth),float(confidence.mean())

def gate(count,depth,fraction=1.,eb=False):
    rates=[]
    for c in count.T:
        q=shrink(c,depth,fraction)[0] if eb else c/(depth*fraction)
        rates.append(q/(q+1/300))
    return np.prod(rates,axis=0)**(1/len(rates))

def resid(x,c,g):
    a=within(np.column_stack([z(v) for v in x]),g)
    b=within(np.column_stack([z(v) for v in c]),g)
    result,rank=orthogonal(a,b)
    return result,len(g)-len(np.unique(g))-rank

def build(d,counts,receptor,fraction):
    den=d['source_den']
    rd=d['receptor_den']
    w=d['W']
    g=d['strata']
    raw=100*counts/(den*fraction)
    lam,confidence=shrink(counts,den,fraction)
    eb=100*lam
    def rings(v):
        a=np.zeros(len(d['mask']))
        a[d['mask']]=v
        return d['ring'](a)
    controls=d['base'].copy()
    controls[8]=w@np.log1p(den)
    controls[10]=w@(100*d['alt']/den)
    local=w@raw
    smooth=w@eb
    distal=rings(raw)
    raw_gate=gate(receptor,rd,fraction)
    eb_gate=gate(receptor,rd,fraction,True)
    # v2 half contrast and a shrunken alternative. Use only available molecules.
    raw_c=controls+distal
    eb_c=raw_c+rings(eb)
    vectors=[]
    dofs=[]
    for x,c in [(local,raw_c),(smooth,eb_c)]:
        v,df=resid([x],c,g)
        vectors.append(v[:,0])
        dofs.append(df)
    for x,r,c in [(local,raw_gate,raw_c),(smooth,eb_gate,eb_c)]:
        # Retain observed main effects even under shrinkage. Absorb receptor
        # variation with sender number, spatial mass, depth and distal exposure.
        main=c+[local,raw_gate,raw_gate**2]
        if x is smooth: main=main+[smooth,eb_gate,eb_gate**2]
        multipliers=[d['near_count'],controls[0],controls[4],controls[6],*distal]
        extra=[z(raw_gate)*z(t) for t in multipliers]
        if x is smooth: extra.extend([z(eb_gate)*z(t) for t in multipliers])
        v,df=resid([z(x)*z(r)],main+extra,g)
        vectors.append(v[:,0])
        dofs.append(df)
    valid=np.array([(v.std()>1e-8 and df>=10) for v,df in zip(vectors,dofs)])
    return np.stack([z(v) if ok else np.zeros_like(v) for v,ok in zip(vectors,valid)]),valid,confidence

def projected_covariance(v,fine):
    w=v/v.shape[1]
    tiles=np.stack([np.bincount(fine,weights=row) for row in w])
    return .75*(w@w.T)+.25*(tiles@tiles.T)

def score_design(d,v,y):
    cov=projected_covariance(v,d['fine'])
    se=np.sqrt(np.maximum(cov.diagonal(),1e-20))
    scores=v@z(y)/len(y)
    return scores,scores/se

def trials(d,rng,noise_rng,reps):
    # Measurements available to the fitted model are restricted to A.
    a=rng.binomial(d['source'],.5)
    ra=rng.binomial(d['receptor'],.5)
    v,ok,conf=build(d,a,ra,.5)
    x=d['W']@(200*(d['source']-a)/d['source_den'])
    r=gate(ra,d['receptor_den'],.5)
    rb=gate(d['receptor']-ra,d['receptor_den'],.5)
    c=d['base']
    dec={'noise':np.zeros_like(x),'count':d['near_count'],'mass':c[0],'spill':c[6],
         'rival':c[9],'alternative':c[10],'gradient':d['gradient'],'depth':c[4],
         'outer':d['far'],'own_ligand':d['own'],'single_marker':d['single'],
         'offset_ring':d['offset'],'distal_curve':d['curve'],'nonlinear_mix':z(c[0])*z(c[6]),
         'receptor':r,'hidden_receptor':rb,'count_by_R':z(d['near_count'])*z(r),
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
    return result,se,ok,conf

