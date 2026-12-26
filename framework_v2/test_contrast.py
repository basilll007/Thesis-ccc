"""Checks using artificial data and, optionally, a prepared section."""
from run import flip, np, holm, prepare, AXES, simulate, p_sign, DECOYS
from itertools import product
from pathlib import Path
import unittest,os

class Validation(unittest.TestCase):
    def test_exact(self):
        x=np.array([.04,-.1,.08,.17,.2,-.03])
        refs=np.array([np.dot(x,s) for s in product([-1,1],repeat=len(x))])
        self.assertAlmostEqual(flip(x),np.mean(abs(refs)>=abs(x.sum())-1e-10))
        self.assertEqual(p_sign([1]*3),.25)
        self.assertTrue(np.allclose(holm([.4,.025,.04]),[.4,.075,.08]))

    def test_missing(self):
        d=dict(xy=np.zeros((2,2)),depth=np.array([50,50]),labels=np.array(['CAF','Macrophage']),
               counts=np.ones((2,1)),genes=['CXCL12'],group='a')
        self.assertIsNone(prepare(d,AXES[0],121)[1])

    @unittest.skipUnless(os.environ.get('PDAC_SECTION'),'set PDAC_SECTION to an extracted U5-a file')
    def test_real_section(self):
        with np.load(Path(os.environ['PDAC_SECTION'])) as f: d=dict(f)
        row,x=prepare(d,AXES[0],32)
        self.assertGreater(row['matched'],100)
        for k in ('count','mass','spill','depth','rival','alternative'):
            self.assertLess(abs(np.corrcoef(x['adjusted'],x[k])[0,1]),1e-8)
        self.assertAlmostEqual(row['score'],np.mean(x['adjusted']*(x['observed']-x['observed'].mean())/x['observed'].std()))
        self.assertLess(np.corrcoef(x['half'],x['hidden'])[0,1],.95)
        self.assertGreater(np.corrcoef(x['raw'],x['count'])[0,1],.1)
        sims=simulate(x,np.random.default_rng(38),1000)
        self.assertTrue(DECOYS.issubset(sims.keys()))
        self.assertTrue(np.allclose(sims['noise'][:,1],sims['count'][:,1]))
        self.assertGreater(sims['ligand_0.25'][:,1].mean(),.03)

if __name__=='__main__': unittest.main()

