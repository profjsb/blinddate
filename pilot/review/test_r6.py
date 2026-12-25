"""Tests of the eccentric-binary fit and the Mira detection term (r6var.py) on made-up data. usage: python3 -m unittest pilot/review/test_r6.py   (needs BLINDDATE_DATA)"""
import os,sys,types,unittest; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.join(H,'..')]; import bdpaths
import numpy as np, r6var as V6, ltpuls
f=bdpaths.code('lteb.py'); M=types.ModuleType('lteb'); M.__file__=f; sys.modules['lteb']=M; exec(compile(V6.patch('lteb',open(f).read(),'ecc'),f,'exec'),M.__dict__)
def star(off,d2,seed=1,n=900,P=1.7):
    rg=np.random.default_rng(seed); t=np.sort(rg.uniform(0,6000,n)); ph=((t-3000)/P)%1; return dict(name=f's{off}{d2}',P=P,type='EA',max=12.,amp=1.),t,12+1.*M.dip(ph-.2,.03)+d2*M.dip(ph-.2-off,.03)+rg.normal(0,.12,n)
class Eccentric(unittest.TestCase):
    def test_moves_when_the_eclipse_is_elsewhere(self):
        v,t,m=star(.36,.6); z=M.template(v,t,m,3000.); self.assertAlmostEqual(V6.LOG[v['name']][0],.36,delta=.015); X=np.linspace(0,1,400,endpoint=False); true=12+M.dip(X-.2,.03)+.6*M.dip(X-.56,.03); self.assertLess(float(np.sqrt(np.mean((z[1]-true)**2))),.06)
    def test_stays_at_half_for_a_circular_orbit(self):
        v,t,m=star(.5,.6); M.template(v,t,m,3000.); self.assertEqual(V6.LOG[v['name']][0],.5)
    def test_stays_at_half_without_a_second_eclipse(self):
        for k in range(3): v,t,m=star(.5,0.,k+5); M.template(v,t,m,3000.); self.assertEqual(V6.LOG[v['name']][0],.5)
class Mira(unittest.TestCase):
    def test_share_unseen(self):
        v=dict(name='m',max=9.,amp=4.); self.assertAlmostEqual(V6.unseen(v,11.),.5,2); self.assertGreater(V6.unseen(v,9.),.8); self.assertLess(V6.unseen(v,13.5),.12)
if __name__=='__main__': unittest.main()
