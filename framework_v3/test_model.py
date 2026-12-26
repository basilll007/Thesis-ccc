import unittest,os
from itertools import product
from evaluate import flip,sign,holm
from design import prepare
from model import np,shrink,gate,build,projected_covariance
from pdac import AXES

class Tests(unittest.TestCase):
    def test_shrinkage(self):
        d=np.array([10.,100.,1000.,1000.,1000.])
        c=np.array([1.,10.,100.,5.,300.])
        q,w=shrink(c,d)
        self.assertTrue(0<w<1)
        self.assertLess(abs(q[0]-c.sum()/d.sum()),abs(q[2]-c.sum()/d.sum()))
        self.assertTrue(np.all(shrink(c*0,d)[0]==0))
        self.assertTrue(np.allclose(shrink(2*c,2*d)[0],shrink(2*c,4*d,.5)[0]))

    def test_subunits(self):
        c=np.array([[1,0],[1,1],[3,2]])
        g=gate(c,np.full(3,100))
        self.assertEqual(g[0],0)
        self.assertTrue(g[2]>g[1]>0)

    def test_exact(self):
        v=np.array([.1,.22,-.11,.44,.23,-.36,.02])
        vals=np.array([np.dot(v,s) for s in product([-1,1],repeat=len(v))])
        self.assertAlmostEqual(flip(v),np.mean(abs(vals)>=abs(v.sum())-1e-10))
        self.assertAlmostEqual(sign(np.array([1,1,1,0,0])),.25)
        self.assertTrue(np.allclose(holm([.01,.02,.5]),[.03,.04,.5]))

    def test_covariance(self):
        w=np.array([[1.,2.,-1.],[2.,1.,-2.]])
        g=np.array([0,0,1])
        K=.75*np.eye(3)+.25*(g[:,None]==g)
        self.assertTrue(np.allclose(projected_covariance(w,g),w@K@w.T/9))

    def test_u5a(self):
        with np.load(os.environ['PDAC_SECTION']) as file: data=dict(file)
        row,d=prepare(data,AXES[0],8481)
        self.assertEqual(row['matched'],1887)
        a=np.random.default_rng(412).binomial(d['source'],.5)
        r=np.random.default_rng(491).binomial(d['receptor'],.5)
        v,ok,_=build(d,a,r,.5)
        self.assertTrue(ok.all())
        for x in [d['near_count'],d['base'][0],d['base'][6]]:
            self.assertLess(np.abs(v@x/len(x)).max(),1e-8)
        for x in [gate(r,d['receptor_den'],.5),d['W']@(200*a/d['source_den'])]:
            self.assertLess(np.abs(v[2:]@x/len(x)).max(),1e-8)
        d['observed']*=0
        d['source']+=3
        d['receptor']+=2
        self.assertTrue(np.allclose(v,build(d,a,r,.5)[0]))

if __name__=='__main__': unittest.main()

