"""Tests of the exposure averaging (r3exp.py) on made-up data. The star matcher (r3start.py) has none. usage: python3 -m unittest pilot/review/test_r3.py   (needs BLINDDATE_DATA)"""
import os,sys,unittest; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.join(H,'..')]; import bdpaths
import numpy as np, r3exp as E, ltpuls as vc
class Average(unittest.TestCase):
    def test_short_exposure_changes_nothing(self):
        G=12+.5*np.sin(2*np.pi*E.X4); a,b=E.average(G,np.linspace(0,1,50),0.); np.testing.assert_allclose(a,b)
    def test_whole_cycle_is_the_mean_flux(self):
        G=12+.5*np.sin(2*np.pi*E.X4); a,_=E.average(G,np.array([.1,.6]),1.); np.testing.assert_allclose(a,-2.5*np.log10(np.mean(10**(-.4*G))),atol=1e-3)
    def test_matches_brute_force(self):
        G=12+.8*np.cos(2*np.pi*E.X4)**3; g=lambda p:np.interp(p%1,np.r_[E.X4,1],np.r_[G,G[0]])
        for ph in(.03,.5,.98): x=ph+.2*((np.arange(20000)+.5)/20000-.5); self.assertAlmostEqual(float(E.average(G,np.array([ph]),.2)[0][0]),-2.5*np.log10(np.mean(10**(-.4*g(x)))),3)
class Recover(unittest.TestCase):
    """light curve recovered from exposures of 20 to 120 min on a star of 0.15 d: the correction must remove most of the smearing"""
    def test_harmonic(self):
        rg=np.random.default_rng(1); n=600; K=4; true=12+.45*np.cos(2*np.pi*E.X4)+.15*np.cos(4*np.pi*E.X4); ph=rg.uniform(0,1,n); w=rg.uniform(20,120,n)/1440/.15
        m=E.average(true,ph,w)[0]+rg.normal(0,.1,n); A=vc.design(ph,K); c0,_=vc.rob(A,m); c,res=E.harm(A,m,c0,ph,K,w,vc.rob,vc.design,dict(max=11.3,amp=1.5))
        e=lambda c:float(np.sqrt(np.mean((vc.design(E.X4,K)@c-true)**2))); print('\nharmonic template error: %.3f mag before, %.3f after'%(e(c0),e(c))); self.assertLess(e(c),.05); self.assertLess(e(c),.6*e(c0))
    def test_eclipse(self):
        import lteb; rg=np.random.default_rng(2); n=1500; P=.9; t=np.sort(rg.uniform(0,6000,n)); T=rg.uniform(20,120,n)/1440; f=1/P; true=12+1.*lteb.dip(E.X4-.3,.03)+.4*lteb.dip(E.X4-.8,.03)
        m=E.average(true,(t-3000)*f,T*f)[0]+rg.normal(0,.12,n); v=dict(P=P,type='EA',max=12.,amp=1.); z0=lteb.template(v,t,m,3000.); z=E.eb(lteb.template,v,t,m,3000.,T)
        e=lambda G:float(np.sqrt(np.mean((G-true)**2))); print('\neclipse template error: %.3f mag before, %.3f after; depth %.2f, %.2f (true 1.00)'%(e(z0[1]),e(z[1]),np.ptp(z0[1]),np.ptp(z[1]))); self.assertLess(e(z[1]),e(z0[1])); self.assertLess(abs(np.ptp(z[1])-1),.15)
if __name__=='__main__': unittest.main()
