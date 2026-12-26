"""Read only the necessary columns from the original Mendeley PDAC-SMI file."""
from pathlib import Path
import numpy as np
import h5py
from scipy.sparse import csr_matrix

T = ('CD4+ T','CD8+ T','Treg')
MAC = ('Macrophage',)
CAF = ('CAF',)
# name, sender classes, receiver classes, ligand, receptors, readout, spillover markers, alternative sender gene
AXES = [
 ('CAF_CXCL12_mac_C1Q', CAF, MAC, 'CXCL12', ('CXCR4',),
  ('C1QA','C1QB','C1QC','CD163','MRC1','SELENOP'), ('COL1A1','COL1A2','DCN','LUM'), 'COL3A1'),
 ('CAF_CXCL12_T_cytotoxic', CAF, T, 'CXCL12', ('CXCR4',),
  ('GZMA','GZMB','PRF1','NKG7','CCL5','CST7'), ('COL1A1','COL1A2','DCN','LUM'), 'COL3A1'),
 ('T_IFNG_mac_IFN', T, MAC, 'IFNG', ('IFNGR1','IFNGR2'),
  ('CXCL9','CXCL10'), ('CD3D','CD3E','CD8A'), 'CCL5')]
GENES = sorted({g for _,_,_,l,r,y,m,a in AXES for g in (l,*r,*y,*m,a)})

def extract(file, cache):
    cache=Path(cache)
    cache.mkdir(exist_ok=True,parents=True)
    with h5py.File(file,'r') as f:
        def cat(k):
            t,n=k.split('/')
            return f[t+'/__categories/'+n].asstr()[:][f[k][:]]
        base=cat('var/probe_type')=='Base'
        neg=cat('var/probe_type')=='Negprob'
        names=list(f['var/gene'].asstr()[:])
        idx=[names.index(g) for g in GENES]
        assert base[idx].all()
        sample=cat('obs/sample_id')
        donor=cat('obs/donor')
        major=cat('obs/annotation_majortypes')
        X=f['X']
        ptr=X['indptr'][:].astype('int64')
        for section in np.unique(sample):
            rows=np.flatnonzero(sample==section)
            i,j=rows[0],rows[-1]+1
            assert j-i==len(rows) and len(set(donor[i:j]))==1
            group=donor[i].split('_')[0]
            sl=slice(ptr[i],ptr[j])
            x=csr_matrix((X['data'][sl],X['indices'][sl],ptr[i:j+1]-ptr[i]),shape=(j-i,len(names)))
            totals=np.asarray(x[:,base].sum(1)).ravel()
            assert np.isfinite(totals).all()
            xy=np.column_stack([f['obs/Center'+c+'_global_px'][i:j] for c in 'XY'])*0.18
            probes=x[:,neg]
            back=np.asarray((probes>0).sum(axis=1)).ravel()/neg.sum()
            keep=totals>=10
            np.savez(cache/(section+'.npz'),group=group,genes=np.array(GENES),
                     xy=xy[keep],labels=major[i:j][keep].astype(str),depth=totals[keep],
                     counts=x[:,idx].toarray()[keep],background=back[keep])
            print(section,group,len(rows),keep.sum(),flush=True)

if __name__=='__main__':
    import sys
    extract(*sys.argv[1:])

