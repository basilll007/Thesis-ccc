"""Local receiver contrasts. No graph, permutation or fit crosses a section."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from scipy.stats import binomtest

def z(v):
    return (v-v.mean())/max(v.std(),1e-10)

def groups(x):
    return np.unique(x,axis=0,return_inverse=True)[1].ravel()

def within(a,g):
    weights=np.bincount(g)
    return a-np.column_stack([np.bincount(g,weights=x)/weights for x in a.T])[g]

def orthogonal(a,controls):
    u,s,_=np.linalg.svd(controls,full_matrices=False)
    q=u[:,s>1e-8]
    return a-q@(q.T@a),len(s[s>1e-8])

def prepare(d,axis,seed,radius=40,guard=12.1,tile=120,shift=0,rings=True,splits=10):
    name,send,recv,l,rr,target,markers,alt=axis
    if set(target)&{l,*rr,*markers,alt} or set(send)&set(recv):
        raise ValueError('Require disjoint readout and exposure/control genes and disjoint cell types')
    lab=d['labels']
    s=np.isin(lab,send)
    r=np.isin(lab,recv)
    xy=d['xy']
    total=d['depth'].astype(float)
    counts=d['counts']
    genes=list(d['genes'])
    def cols(gs):
        return counts[:,[genes.index(x) for x in gs]].astype(float)
    out=dict(axis=name,group=str(d['group']),cells=len(lab),senders=s.sum(),receivers=r.sum())
    if not set([l,*rr,*target,*markers,alt])<=set(genes) or not s.any() or not r.any():
        return out,None
    ligand=cols([l]).ravel()
    read=cols(target)
    background=d['background']
    def fold(v,m):
        return (v[m]>0).mean(axis=0)/max(background[m].mean(),1e-8)
    of=fold(read,r)
    out.update(ligand_fold=fold(ligand,s),min_receptor_fold=fold(cols(rr),r).min(),
               n_readouts_2x=int((of>=2).sum()),readout_folds='|'.join(f'{g}={v:.3f}' for g,v in zip(target,of)))
    # Build a local receiver by cell matrix for this section only.
    coo=cKDTree(xy[r]).sparse_distance_matrix(cKDTree(xy),radius,output_type='coo_matrix')
    a,b,dist=coo.row,coo.col,coo.data
    m=s[b]
    nearest=np.full(r.sum(),np.inf)
    np.minimum.at(nearest,a[m],dist[m])
    n=np.bincount(a[m],minlength=r.sum())
    eligible=(nearest>guard)&(n>0)
    out.update(eligible=eligible.sum())
    ids=np.flatnonzero(r)[eligible]
    if len(ids)<2: return out,None
    loc=xy[ids]
    subtype=np.unique(lab[ids],return_inverse=True)[1]
    strata=groups(np.c_[np.floor((loc+shift)/tile),n[eligible],subtype])
    keep=np.bincount(strata)[strata]>=2
    ids=ids[keep]
    loc=xy[ids]
    out.update(matched=len(ids))
    if len(ids)<40: return out,None
    g=np.unique(strata[keep],return_inverse=True)[1].ravel()
    # Never pool cells with zero source cells or an overlapping source centroid.
    nonself=(b!=np.flatnonzero(r)[a])
    def graph(w):
        return csr_matrix((w,(a,b)),shape=coo.shape)[eligible][keep]
    G=graph(nonself.astype(float))
    W=graph(np.exp(-dist/20)*nonself)
    depth=np.log1p(total)
    # Keep the ligand outside its own normalisation denominator.
    den=np.maximum(total-ligand,1.)
    L=100*ligand/den
    rng=np.random.default_rng(seed)
    A=200*rng.binomial(ligand.astype(int),.5)/den
    B=2*L-A
    x=W@(s*L)
    xa=W@(s*A)
    xb=W@(s*B)
    rival=W@((~s)*L)
    altx=W@(s*100*cols([alt]).ravel()/total)
    mass=W@s.astype(float)
    near=nearest[eligible][keep]
    num=n[eligible][keep]
    Y=np.log1p(1e4*read[ids]/total[ids,None]).mean(1)
    spill=np.log1p(1e4*cols(markers)[ids]/total[ids,None]).mean(1)
    # Project out nuisance variables after absorbing exact matched-group effects.
    controls=[mass,mass**2,near,near**2,depth[ids],depth[ids]**2,spill,spill**2,
              W@(s*depth),rival,altx,G@r.astype(float),G@np.ones(len(lab)),
              G@(lab=='Malignant').astype(float),background[ids]]
    # Competing distal sources. The fixed first two annuli span 40-80 um
    # at the primary radius. A third annulus controls longer-range variation.
    outer=cKDTree(loc).sparse_distance_matrix(cKDTree(xy[s]),3*radius,output_type='coo_matrix')
    dist_o=outer.data
    def ring(lo,hi,scale,expr=L):
        weight=((dist_o>lo*radius)&(dist_o<=hi*radius))*np.exp(-dist_o/scale)
        return np.bincount(outer.row,weights=weight*expr[s][outer.col],minlength=len(ids))
    far=ring(1,2,20)
    if rings:
        controls.extend([ring(1,1.5,20),ring(1.5,2,20),ring(2,3,20)])
    C=np.column_stack([z(v) for v in controls])
    V=within(np.column_stack([x,xa,xb,Y]),g)
    R,rank=orthogonal(V,within(C,g))
    df=len(ids)-len(np.unique(g))-rank
    out.update(df=df,strata=len(np.unique(g)),varying=int(np.count_nonzero(abs(V[:,0])>1e-9)))
    if df<25 or np.any(R.std(0)<1e-8) or out['varying']<20: return out,None
    score=z(R[:,0])
    outcome=z(R[:,3])
    out.update(score=np.mean(score*z(Y)),partial_r=np.mean(score*outcome),naive_r=np.mean(z(x)*z(Y)),
               split_r=np.mean(z(R[:,1])*z(R[:,2])),retained_variance=R[:,0].var()/x.var(),
               receptor_detected=np.mean(np.all(cols(rr)[ids]>0,axis=1)))
    def outer_design(expr):
        return [ring(lo,hi,20,expr) for lo,hi in ((1,1.5),(1.5,2),(2,3))]
    return out,dict(W=W[:,s],strata=g,source=ligand[s].astype(int),source_den=den[s],
        receptor=cols(rr)[ids].astype(int),receptor_den=np.maximum(total[ids]-cols(rr)[ids].sum(1),1),
        observed=Y,base=controls[:15],full=score,near_count=num,ring=outer_design,
        alt=cols([alt]).ravel()[s],mask=s,location=loc,far=far,offset=ring(1.2,2.4,48),
        curve=np.log1p(10*far),single=np.log1p(cols(markers)[ids,0]),own=L[ids],
        gradient=np.sin(loc[:,0]/40)+np.cos(loc[:,1]/40),
        fine=groups(np.floor((loc+23)/65)),regional=groups(np.floor(loc/120)))

