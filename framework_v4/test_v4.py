import unittest
from latent import np,mixtures,moments,all_models
from model import projected_covariance,gate
from design import prepare
from pdac import AXES
from evaluate import flip,sign
from itertools import product
from pathlib import Path
import pandas as pd

class Verification(unittest.TestCase):
    def test_dependent_rates(self):
        rng=np.random.default_rng(737)
        rates=np.repeat(np.array([.001,.04]),500)
        d=np.full((len(rates),2),100)
        y=rng.poisson(d*rates[:,None])
        g,i,j,p=mixtures(y,d)
        np.testing.assert_allclose(i.sum(1),1)
        np.testing.assert_allclose(j.sum(1),1)
        self.assertTrue(np.isclose(p.sum(),1))
        mu,v=moments(g,i,np.ones(len(d)))
        self.assertLess(np.max(abs(mu[:,2]-mu[:,0]*mu[:,1])),1e-10)
        joint,_=moments(g,j,np.ones(len(d)))
        self.assertGreater(np.mean(joint[:,2]-joint[:,0]*joint[:,1]),1e-5)
        self.assertTrue(np.all(v>=0))

    def test_variance(self):
        grid=np.array([[.01,.01],[.04,.001]])
        w=np.array([[.4,.6]])
        x=grid[:,0]*200*grid[:,1]/(grid[:,1]+1/300)
        mu,v=moments(grid,w,np.array([2.]))
        self.assertAlmostEqual(v[0,2],.4*.6*(x[0]-x[1])**2)

    def test_exact_patient(self):
        v=np.array([.23,.09,-.5,.74,.02,.11])
        all_sums=np.array(list(product([-1,1],repeat=len(v))))@v
        self.assertAlmostEqual(flip(v),(abs(all_sums)>=abs(v.sum())-1e-10).mean())
        self.assertAlmostEqual(sign(np.array([1,1,1,0])),.25)

    def test_blind_and_orthogonal(self):
        with np.load('work/cache/U5-a.npz') as f: data=dict(f)
        row,d=prepare(data,AXES[0],8481)
        self.assertEqual(row['matched'],1887)
        rng=np.random.default_rng(720)
        a=rng.binomial(d['source'],.5)
        ra=rng.binomial(d['receptor'],.5)
        v,ok,_=all_models(d,a,ra,.5)
        self.assertTrue(ok.all())
        for val in [d['near_count'],d['base'][0],d['base'][6]]:
            self.assertLess(np.abs(v@val/len(val)).max(),1e-7)
        for val in [d['W']@(200*a/d['source_den']),gate(ra,d['receptor_den'],.5)]:
            self.assertLess(np.abs(v[7]@val/len(val)),1e-7)
        d['observed']*=0
        d['source']+=9
        d['receptor']+=7
        np.testing.assert_allclose(v,all_models(d,a,ra,.5)[0])

    def test_resolved(self):
        import resolved
        with np.load('work/cache/U5-a.npz') as f: data=dict(f)
        row,d=prepare(data,AXES[0],8481)
        rng=np.random.default_rng(827)
        a=rng.binomial(d['source'],.5)
        r=rng.binomial(d['receptor'],.5)
        v,ok,diag=resolved.all_models(d,a,r,.5)
        self.assertTrue(ok.all())
        self.assertLess(diag[0]['covariance_abs'],1e-12)
        self.assertGreater(diag[1]['covariance_abs'],1e-8)
        for val in [d['near_count'],d['base'][0],d['base'][6]]:
            self.assertLess(np.abs(v@val/len(val)).max(),1e-7)
        d['observed']*=0
        d['source']+=9
        d['receptor']+=7
        np.testing.assert_allclose(v,resolved.all_models(d,a,r,.5)[0])

    def test_weighted_replay(self):
        from compare import aggregate
        first=Path('work/precision')
        if not first.exists():self.skipTest('Requires precision simulations')
        axis='CAF_CXCL12_mac_C1Q'
        # Independent replay of one complete paired primary simulation block.
        snapshots={}
        for f in sorted(first.glob(axis+'__*.npz')):
            with np.load(f) as d:
                idx=d['scenarios'].tolist().index('ligand_0.25')
                x=d['scores'][:,idx,:,6]/d['se'][:,None,6]
                w=d['weights'][:,None,6]
                self.assertTrue(np.isfinite(w).all() and np.all(w>0))
                snapshots.setdefault(str(d['group']),[]).append(x*w)
        effect=np.stack([np.mean(parts,axis=0) for parts in snapshots.values()])
        rate=(flip(effect)<=.01).mean()
        self.assertAlmostEqual(rate,.5138)
        table=pd.read_csv('precision/summary.csv')
        actual=table[(table.axis==axis)&(table.test=='historical')&(table.reference=='v3')].iloc[0]
        self.assertAlmostEqual(actual.v4,rate)

    def test_reference(self):
        a=pd.read_csv('results/estimates.csv')
        b=pd.read_csv('../framework_v3/results/estimates.csv')
        a['method']=a.method.replace({'v3':'EB','v3_R':'EB_interaction','raw_R':'raw_interaction'})
        both=a.merge(b,on=['method','section','axis'])
        self.assertEqual(len(both),132)
        np.testing.assert_allclose(both.score_x,both.score_y,atol=1e-8)
if __name__=='__main__': unittest.main()
