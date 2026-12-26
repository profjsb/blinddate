"""Tests of the exact asteroid places and the rule for hidden asteroids (r8comb.py), the color terms (r8blue.py) and the field statistics (r8stats.py).
usage: python3 -m unittest pilot/review/test_r8.py   (needs BLINDDATE_DATA)"""
import os,sys,types,unittest; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.join(H,'..')]; import bdpaths
import numpy as np, r8comb as R8, r8blue as B8, r8stats as S8
RE=4.26352e-5
def tan0(ra0,de0):
    def tan(ra,de):
        q,d=np.radians(ra-ra0),np.radians(de); d0=np.radians(de0); c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(q); return np.degrees(np.cos(d)*np.sin(q)/c)*3600,np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(q))/c)*3600
    return tan
class Places(unittest.TestCase):
    def test_parallax_curve(self):
        """a body at rest on the equator 0.1 au away: in the middle of 3 hr the straight line misses by the sagitta of the parallax"""
        T=tan0(0.,0.); s=types.SimpleNamespace(lat=0.,lon=0.); q=np.array([[.1,0.,0.]]); best=0
        for t0 in 2451545+np.arange(0,1,.02):
            a,m,b=(np.array(R8.places(q,q,f,t0+f*.125,s,RE,T,0.))[:,0] for f in(0.,.5,1.)); best=max(best,float(np.hypot(*(m-(a+b)/2))))
        amp=np.degrees(RE/.1)*3600; self.assertAlmostEqual(best,amp*(1-np.cos(np.pi/8)),delta=.05*best); self.assertAlmostEqual(best,6.7,delta=.3)
    def test_matches_astropy(self):
        from astropy.coordinates import EarthLocation; from astropy.time import Time; import astropy.units as u
        t=2429679.93; s=types.SimpleNamespace(lat=-29.,lon=26.4); q=np.array([[.15,.1,-.05]]); l=EarthLocation.from_geodetic(26.4,-29.,0.,ellipsoid='WGS84'); th=np.radians((280.46061837+360.98564736629*(t-2451545)+26.4)%360); R=np.hypot(l.x.value,l.y.value)/1.495978707e11; o=np.array([R*np.cos(th),R*np.sin(th),l.z.value/1.495978707e11]); v=q[0]-o; ra,de=np.degrees(np.arctan2(v[1],v[0])),np.degrees(np.arcsin(v[2]/np.linalg.norm(v))); T=tan0(33.,-15.); x,y=R8.places(q,q,.3,t,s,RE,T,33.); a,b=T(ra,de); self.assertLess(float(np.hypot(x[0]-a,y[0]-b)),.4)      # a round Earth instead of the ellipsoid: up to 0.2 per cent of 45 arcsec
class Hidden(unittest.TestCase):
    def test_only_the_hidden_one_is_dropped(self):
        from scipy.spatial import cKDTree
        s=types.SimpleNamespace(G8=dict(STAR=cKDTree([[0.,0.],[500.,0.]]))); x,y=np.array([5.,505.,200.]),np.zeros(3); pd=np.full(3,.6); R8.Opt.near=12.
        try: self.assertEqual(R8.chance(s,pd,x,y,np.array([40.,3.,40.])).tolist(),[0.,.6,.6])      # hidden; next to a star but matched; free
        finally: R8.Opt.near=0.
        self.assertEqual(R8.chance(s,pd,x,y,np.full(3,40.)).tolist(),[.6]*3)
class Color(unittest.TestCase):
    def test_scale(self): self.assertEqual(B8.term(dict(medianColortermAtlas='0.5',medianColortermApass='-1')),.5); self.assertAlmostEqual(B8.term(dict(medianColortermAtlas='',medianColortermApass='-1')),-.39); self.assertIsNone(B8.term({}))
    def test_rule(self):
        B8._T.clear(); B8._T.update(plate={'mc1':-.6,'mc2':.5,'b7':.6},series=dict(mc=.5,b=0.))
        try: self.assertEqual([B8.blue(dict(series=s,plate_number=n)) for s,n in(('mc','1'),('mc','2'),('mc','3'),('b','7'),('b','8'))],[False,True,False,True,True])
        finally: B8._T.clear()
class Fields(unittest.TestCase):
    def test_interval_and_permutation(self):
        a=np.array([3]*5+[0]*5); b=np.array([1,2]*5); w=lambda q:q[1]-q[0]; self.assertGreater(w(S8.boot([a],20000)),w(S8.boot([b],20000))); self.assertGreater(S8.perm(a,b),.9); self.assertLess(S8.perm(np.full(10,3),np.zeros(10,int)),.001)
if __name__=='__main__': unittest.main()
