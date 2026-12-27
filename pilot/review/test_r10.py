"""Tests of the rules of r10comb.py and of the correlation measure of r10stats.py. usage: python3 -m unittest pilot/review/test_r10.py   (needs BLINDDATE_DATA)"""
import os,sys,unittest,types; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.join(H,'..')]; import bdpaths
import numpy as np, r8comb as R, r10comb as C, r10stats as S
from scipy.spatial import cKDTree
class Rules(unittest.TestCase):
    def setUp(self): self.s=types.SimpleNamespace(G8=dict(STAR=cKDTree(np.array([[0.,0.],[500.,0.]])))); self.old=R.Opt.near
    def tearDown(self): R.Opt.near=self.old
    def test_strict_leaves_out_matched_and_unmatched(self):
        """next to a star, matched (d=3) or not (d=30): no weight and no match; away from stars: untouched"""
        R.Opt.near=12.; x,y=np.array([5.,5.,100.]),np.zeros(3); d=np.array([3.,30.,3.]); p=C.strict(self.s,np.array([.7,.7,.7]),x,y,d); self.assertEqual(p.tolist(),[0.,0.,.7]); self.assertEqual((d<12).tolist(),[False,False,True])
    def test_off_changes_nothing(self): R.Opt.near=0.; d=np.array([3.]); self.assertEqual(C.strict(self.s,np.array([.7]),np.array([5.]),np.zeros(1),d).tolist(),[.7]); self.assertEqual(d.tolist(),[3.])
    def test_freed_share(self):
        """the share asked for, the same choice every time, and the smaller share inside the larger"""
        K=[(round(i*7.3%9000,1),round(i*3.1%7000,1)) for i in range(200000)]; a=np.array([C.freed('b1',k,.0026) for k in K]); b=np.array([C.freed('b1',k,.0104) for k in K]); self.assertAlmostEqual(a.mean(),.0026,delta=.0006); self.assertAlmostEqual(b.mean(),.0104,delta=.0012); self.assertTrue(b[a].all()); self.assertFalse(C.freed('b1',K[0],0.)); self.assertEqual(a[:500].tolist(),[C.freed('b1',k,.0026) for k in K[:500]])
class Within(unittest.TestCase):
    def test_known_correlation(self):
        """groups that share half of their variance, and groups that share none"""
        rg=np.random.default_rng(3); f=lambda c:S.within([np.sqrt(c)*rg.normal()+np.sqrt(1-c)*rg.normal(size=n) for n in rg.integers(1,6,3000)]); r,lo,hi=f(.5); self.assertAlmostEqual(r,.5,delta=.06); self.assertTrue(lo<r<hi); r,lo,hi=f(0.); self.assertTrue(lo<0<hi and abs(r)<.05)
    def test_field_distance(self): self.assertAlmostEqual(S.sep('10_41','10_44'),3.,places=6); self.assertAlmostEqual(S.sep('359.5_0','0.5_0'),1.,places=6)
if __name__=='__main__': unittest.main()
