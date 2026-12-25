"""Tests of the filter conditions (r5band.py) and the sky projection (r5own.py) on made-up data. usage: python3 -m unittest pilot/review/test_r5.py   (needs BLINDDATE_DATA)"""
import os,sys,unittest; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.join(H,'..')]; import bdpaths
import numpy as np, wcsfit as W, r5band as B, r5own as O
LAM=np.arange(350,811,5.); X=1/np.array([366.,438.,545.,641.,798.])
def field(n,tiles,color,seed=1,lam=438.):
    """stars whose magnitudes are linear in 1/wavelength with slope set by color; plate magnitudes at lam with 0.1 mag noise"""
    rg=np.random.default_rng(seed); v=rg.uniform(10,15,n); c=color*rg.normal(0,1,n); m=lambda l:v+c*(1/l-1/545.)*2000; s=np.zeros((n,12)); s[:,10]=m(lam)*.9-20+rg.normal(0,.1,n); s[:,11]=rg.integers(0,tiles,n); return np.stack([m(l) for l in LAM],1),s
class Filter(unittest.TestCase):
    def test_finds_the_wavelength(self):
        P,s=field(300,20,.6); C,dof=B.curve(P,s); j,lr=B.test(C,dof,LAM); self.assertLess(abs(LAM[j]-438),25); self.assertTrue(B.new(dict(dof=dof,lr=lr,edge=False)))
    def test_one_color_is_refused(self):
        P,s=field(300,20,0.); C,dof=B.curve(P,s); j,lr=B.test(C,dof,LAM); self.assertLess(lr,1e-3); self.assertFalse(B.new(dict(dof=dof,lr=lr,edge=False)))
    def test_too_few_stars_per_tile_are_refused(self):
        P,s=field(42,36,.6); _,dof=B.curve(P,s); self.assertLess(dof,20)
class Sky(unittest.TestCase):
    def test_projection_round_trip(self):
        rg=np.random.default_rng(3)
        for r0,d0 in((10.,-60.),(359.5,5.),(180.,80.)):
            x=rg.uniform(-15000,15000,(200,2)); np.testing.assert_allclose(W.tan(*O.untan(x,r0,d0),r0,d0),x,atol=1e-5)
if __name__=='__main__': unittest.main()
