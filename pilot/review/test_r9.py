"""Tests of the orbits and the ground errors of r9where.py. usage: python3 -m unittest pilot/review/test_r9.py   (needs BLINDDATE_DATA)"""
import os,sys,glob,unittest; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.join(H,'..')]; import bdpaths
import numpy as np, astprop as A, r9where as R9
class Orbits(unittest.TestCase):
    def test_against_horizons(self):
        """main-belt asteroids brought back to JPL's own states of about 1950, 1970 and 1990: within an arcminute as seen from 1.5 au, where two-body orbits are off by far more"""
        E,N=A.elements(bdpaths.DATA,15.5); ix={n.split()[0]:i for i,n in enumerate(N)}; Y=[]
        for n in('3','5','11','21','30','113','200','335','404','678'):
            f=glob.glob(f'{bdpaths.DATA}/*/show/vec/{n}.txt')
            if f: L=[l.split(',') for l in open(f[0]).read().split('$$SOE')[1].split('$$EOE')[0].strip().split('\n')]; Y.append((ix[n],{round(float(l[0]),1):[float(v) for v in l[2:5]] for l in L}))
        self.assertGreater(len(Y),4); T=np.array(sorted(t for t in Y[0][1] if 2433200<t<2448000))[[0,2,4]]; bad=[]; two=[]
        ep=E[Y[0][0],0]; Y=[y for y in Y if E[y[0],0]==ep]; self.assertGreater(len(Y),4); e=E[[i for i,_ in Y]]; Z=R9.integrate((e,T,2.))      # one epoch, one integration
        for t,z in zip(T,Z):
            w=A.state(e,np.full(len(e),t))[0]; bad+=[np.linalg.norm(z[k,:3]-s[t]) for k,(_,s) in enumerate(Y)]; two+=[np.linalg.norm(w[k]-s[t]) for k,(_,s) in enumerate(Y)]
        arcmin=lambda d:np.degrees(np.array(d)/1.5)*60; self.assertLess(np.median(arcmin(bad)),1.); self.assertLess(max(arcmin(bad)),5.); self.assertGreater(np.median(arcmin(two)),20*np.median(arcmin(bad)))
class Ground(unittest.TestCase):
    def test_scales_with_distance_and_number(self):
        """bodies that differ in distance and motion; twice as far, twice the error for the same angular motion"""
        c=np.array([1.,0,0]); ex,ey=np.array([0,1.,0]),np.array([0,0,1.]); e=np.zeros(3); r=np.array([[1.,.01,0],[2.,0,.01],[1.5,-.01,-.01],[1.2,.005,.01],[1.8,-.01,.005]]); v=np.array([[0,-.004,.001],[0,-.003,0],[0,-.0035,-.001],[0,-.0038,.0005],[0,-.003,.001]]); jd=2451545.; la,lo=.3,np.radians(-280.46)
        a=[R9.ground(r,v,e,e,jd,la,lo,ex,ey,n)[0] for n in(2,3,5)]; self.assertTrue(a[0]>=a[1]>=a[2]>0); b=R9.ground(2*r,2*v,e,e,jd,la,lo,ex,ey,5)[0]; self.assertAlmostEqual(b/a[2],2.,delta=.1)
if __name__=='__main__': unittest.main()
