"""Revision with gamma-distributed sender rates integrated under the joint grid."""
from latent import np,z,gate,resid,build,product
from scipy.spatial import cKDTree

def local_posterior(d,a,ra,fraction):
    W=d['W']
    M=W.copy()
    M.data[:]=1.
    sd=d['source_den']*fraction
    rd=d['receptor_den']*fraction
    K=min(16,len(rd))
    _,neigh=cKDTree(d['location']).query(d['location'],k=K)
    neigh=np.where(neigh==np.arange(len(rd))[:,None],-1,neigh)
    row=np.arange(len(rd))[:,None]
    valid=neigh>=0
    # Same receiver type within the section. The prior is a small leave-self-out
    # perturbation and does not use targets.
    means=np.maximum(ra.sum(0)/rd.sum(),1e-10)
    context=(ra[neigh]*valid[:,:,None]).sum(1)+1500*means
    context/=((rd[neigh]*valid).sum(1)+1500)[:,None]
    scale=np.clip((context/means)**.35,.5,2.)
    levels=np.array([.015,.35,1.,2.8,9.])
    idx=np.array(list(product(range(len(levels)),repeat=1+ra.shape[1])))
    lam=levels*max(a.sum()/sd.sum(),1e-10)
    k=.6
    logs=[];gates=[]
    # Marginal negative binomial likelihood under Gamma(k,k/lambda).
    beta=k/lam
    den=sd[:,None]+beta
    logs.append(M@(-a[:,None]*np.log(den)-k*np.log1p(sd[:,None]/beta)))
    # Conditional sender posterior mean and variance at every grid node.
    x=100*(W@((a[:,None]+k)/den))
    var=10000*(W.power(2)@((a[:,None]+k)/den**2))
    for j,mu in enumerate(means):
        rates=scale[:,j,None]*(mu*levels)
        logs.append(ra[:,j,None]*np.log(rates)-rd[:,None]*rates)
        gates.append(rates/(rates+1/300))
    kernels=[np.exp(v-v.max(1,keepdims=True)) for v in logs]
    def em(kernel,prior,strength):
        p=prior.copy()
        for _ in range(20):
            p=(p*(kernel.T@(1/np.maximum(kernel@p,1e-250)))+strength*prior)/(len(kernel)+strength)
        return p
    ind=np.ones(len(idx))
    jointlog=np.zeros((len(rd),len(idx)))
    g=np.ones_like(jointlog)
    for j,K0 in enumerate(kernels):
        ind*=em(K0,np.ones(5)/5,1.)[idx[:,j]]
        jointlog+=logs[j][:,idx[:,j]]
        if j: g*=gates[j-1][:,idx[:,j]]
    g**=(1/len(gates))
    kernel=np.exp(jointlog-jointlog.max(1,keepdims=True))
    X=x[:,idx[:,0]]
    V=var[:,idx[:,0]]
    for prior in [ind,em(kernel,ind,.05*len(rd))]:
        p=kernel*prior
        p/=p.sum(1,keepdims=True)
        def E(v):return np.einsum('ij,ij->i',p,v)
        dose=E(X)
        r=E(g)
        prod=E(X*g)
        centered=(X-dose.mean())*(g-r.mean())
        vx=E(V+X**2)-dose**2
        vi=E(V*(g-r.mean())**2+centered**2)-E(centered)**2
        yield dose,r,prod,E(centered),np.maximum(vx,0),np.maximum(vi,0)

def all_models(d,a,ra,fraction):
    ref,ok,_=build(d,a,ra,fraction)
    if fraction==1: ref[0]=d['full']
    W=d['W']; den=d['source_den']; strata=d['strata']
    c=d['base'].copy()
    c[8]=W@np.log1p(den)
    c[10]=W@(100*d['alt']/den)
    rates=100*a/(fraction*den)
    expr=np.zeros(len(d['mask']))
    expr[d['mask']]=rates
    rings=d['ring'](expr)
    local=W@rates
    r0=gate(ra,d['receptor_den'],fraction)
    main=c+rings+[r0,r0**2]
    terms=[d['near_count'],c[0],c[4],c[6],*rings]
    vectors=list(ref); valid=list(ok); diag=[]
    for x,r,prod,center,vx,vi in local_posterior(d,a,ra,fraction):
        ctrl=main+[local,x,r,r*r]+[z(u)*z(t) for u in (r0,r) for t in terms]
        ctrl.extend(z(u)*z(c[4]) for u in (local,x))
        for s,var,controls in [(x,vx,main),(center,vi,ctrl)]:
            v,df=resid([s],controls,strata)
            # Dampen unusually uncertain contrasts. Reproject after weighting.
            damp=(1+var/max(1e-15,var.mean()+s.var()))**(-.5)
            v,_=resid([damp*v[:,0]],controls,strata)
            usable=df>=10 and v.std()>1e-8 and a.sum()>0 and np.all(ra.sum(0)>0)
            vectors.append(z(v[:,0]) if usable else np.zeros_like(s))
            valid.append(usable)
        def precision_proxy(vector,driver,uncertainty):
            spread=np.sqrt(driver.var()+uncertainty.mean())
            return max(1e-8,float(np.mean(vector*(driver-driver.mean()))/max(spread,1e-12)))
        diag.append(dict(info_ligand=precision_proxy(vectors[-2],x,vx),
                     info_interaction=precision_proxy(vectors[-1],center,vi),mean_x=x.mean(),mean_gate=r.mean(),mean_product=prod.mean(),
                     covariance_abs=abs(prod-x*r).mean(),posterior_sd_centered=np.sqrt(vi).mean(),
                     interaction_reliability=center.var()/max(1e-15,center.var()+vi.mean())))
    return np.stack(vectors),np.array(valid),diag
