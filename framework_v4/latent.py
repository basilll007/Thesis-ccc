"""v4 joint count model. Every fit is local to one tissue section."""
from model import np, z, gate, resid, build, projected_covariance
from scipy.special import softmax
from itertools import product

NAMES=['v2','v3','raw_R','v3_R','independent','independent_R','v4','v4_R']

def mixtures(y,offset,iterations=25):
    """Finite Poisson mixing distribution with stabilized composite EM.
    y columns are local pooled ligand counts followed by receptor subunits.
    No program scores or withheld counts enter this function.
    """
    if np.any(offset<=0) or np.any(y<0): raise ValueError('Invalid counts or offset')
    mu=np.maximum(y.sum(0)/offset.sum(0),1e-10)
    grid=np.array(list(product([.015,.35,1.,2.8,9.],repeat=y.shape[1])))*mu
    terms=y@np.log(grid.T)-offset@grid.T
    kernel=np.exp(terms-terms.max(1,keepdims=True))
    def fit(k):
        p=np.ones(k.shape[1])/k.shape[1]
        for _ in range(iterations):
            new=p*(k.T@(1/np.maximum(k@p,1e-280)))+1/k.shape[1]
            p=new/new.sum()
        return p
    marginal=[]
    for j in range(y.shape[1]):
        gj=np.unique(grid[:,j])
        logp=y[:,j,None]*np.log(gj)-offset[:,j,None]*gj
        p=fit(np.exp(logp-logp.max(axis=1,keepdims=True)))
        marginal.append(p[np.searchsorted(gj,grid[:,j])])
    independent=np.prod(marginal,axis=0)
    # Mild regularization toward independence. One prior observation per 20 rows.
    joint=independent.copy()
    for _ in range(iterations):
        update=joint*(kernel.T@(1/np.maximum(kernel@joint,1e-280)))
        joint=(update+.05*len(y)*independent)/(1.05*len(y))
    def posterior(prior):
        post=kernel*prior
        return post/post.sum(1,keepdims=True)
    return grid,posterior(independent),posterior(joint),joint

def moments(grid,post,mass):
    ligand=100*grid[:,0]
    receptor=np.prod(grid[:,1:]/(grid[:,1:]+1/300),axis=1)**(1/(grid.shape[1]-1))
    states=np.column_stack([ligand,receptor,ligand*receptor])
    scales=np.column_stack([mass,np.ones_like(mass),mass])
    means=(post@states)*scales
    variances=np.maximum(0,(post@(states**2))*scales**2-means**2)
    return means,variances

def joint_design(d,a,ra,fraction):
    den=d['source_den']
    rd=d['receptor_den']
    W=d['W']
    binary=W.copy()
    binary.data[:]=1
    y=np.column_stack([binary@a,ra])
    offset=fraction*np.column_stack([binary@den,np.broadcast_to(rd[:,None],ra.shape)])
    grid,ind,post,prior=mixtures(y,offset)
    c=d['base'].copy()
    c[8]=W@np.log1p(den)
    c[10]=W@(100*d['alt']/den)
    raw=100*a/(fraction*den)
    expr=np.zeros(len(d['mask']))
    expr[d['mask']]=raw
    distal=d['ring'](expr)
    local=W@raw
    r0=gate(ra,rd,fraction)
    base=c+distal
    g=d['strata']
    # Guard against depth-dependent detection and competing spatial sources.
    terms=[d['near_count'],c[0],c[4],c[6],*distal]
    out=[];valid=[];diag=[]
    for posterior in [ind,post]:
        mu,var=moments(grid,posterior,c[0])
        x,r,xr=mu.T
        # Reliability damping before projection preserves nuisance orthogonality.
        def attenuate(signal,v):
            weight=1/np.sqrt(1+v/max(signal.var(),1e-10))
            return (signal-signal.mean())*weight
        main=base+[r0,r,r0**2,r**2]
        extra=[z(t)*z(gateval) for t in terms for gateval in (r0,r)]
        extra+= [z(t)*z(c[4]) for t in (local,x)]
        for s,v,controls in [(x,var[:,0],main),(xr,var[:,2],main+[local,x]+extra)]:
            vec,df=resid([attenuate(s,v)],controls,g)
            ok=df>=10 and vec.std()>1e-8 and y.sum(0).min()>0
            valid.append(ok)
            out.append(z(vec[:,0]) if ok else np.zeros(len(y)))
        diag.append(dict(mean_x=x.mean(),mean_gate=r.mean(),mean_product=xr.mean(),
                         posterior_sd_product=np.sqrt(var[:,2]).mean(),
                         covariance_abs=np.abs(xr-x*r).mean(),
                         product_reliability=xr.var()/max(1e-15,xr.var()+var[:,2].mean())))
    return np.array(out),np.array(valid),diag

def all_models(d,a,ra,fraction):
    ref,ok,_=build(d,a,ra,fraction)
    if fraction==1: ref[0]=d['full']
    vec,v,diag=joint_design(d,a,ra,fraction)
    return np.vstack([ref,vec]),np.r_[ok,v],diag

