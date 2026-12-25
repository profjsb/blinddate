"""Rerun the scoring of the random tests with ONE thing changed, for the referee's questions. The scoring scripts themselves (ltcomb.py, lpcomb.py,
tbcomb.py) are read and patched in memory, so everything else is exactly the frozen code. Reads the data folder, writes only to OUT.
usage: rvcomb.py OUT R plate Vlim KIND VARIANT [-ctl mirror|flip|rot]
KIND     lt full method (test 3's rules), lp the same without eclipsing binaries, tb test 2's locked version
VARIANT  base      nothing changed (must reproduce the saved result)
         blind     light curves leave out only the plate itself, known by its number. The frozen code also left out every other exposure within
                   0.5 d of the LOGGED time, which a blind search cannot know
         nn        asteroid term = exact likelihood ratio of the nearest-detection distance: 1-p+p exp(-d^2/2s^2)(1+1/(2 pi s^2 rho))
         comb-S-A  night comb with the Sun below -S deg and the plate centre above A deg (frozen: comb-12-20)
Variants may be joined with +, for example blind+nn."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import types
OUT,R,p,Vl,KIND,VAR=sys.argv[1:7]; CTL=sys.argv[7:]; OUTD=f'{OUT}/{os.path.basename(R)}/{KIND}_{VAR}'; NOTE=f'{OUTD}/note_{p}.json'; os.makedirs(OUTD,exist_ok=True); vs=VAR.split('+')
def sub(s,a,b,n=1):
    assert s.count(a)==n,(a,s.count(a)); return s.replace(a,b)
s=open(bdpaths.code(KIND+'comb.py')).read()
if 'blind' in vs:
    cut=" and abs(float(x['date_jd'])-tl)>.5"
    for m in {'lt':('ltpuls','lteb'),'lp':('ltpuls',),'tb':('varclock2',)}[KIND]:
        M=types.ModuleType(m); M.__file__=bdpaths.code(m+'.py'); sys.modules[m]=M; exec(compile(sub(open(M.__file__).read(),cut,''),M.__file__,'exec'),M.__dict__)
    for c in {'lt':('ltp','lte'),'lp':('ltp',),'tb':('tbv',)}[KIND]: s=sub(s,"f'{R0}/show/"+c+"_{p}.npz'","f'"+OUTD+"/"+c+"_{p}.npz'")
pat=[]
if 'nn' in vs:
    s=sub(s,"np.log1p(-pd+pd*np.exp(-.5*(d/SIG)**2)/(2*np.pi*SIG**2*rho))","np.log1p(-pd+pd*np.exp(-.5*(d/SIG)**2)*(1+1/(2*np.pi*SIG**2*rho)))")
    pat.append(("np.log1p(-pd+pd*np.exp(-.5*(d/SIG)**2)/(2*np.pi*SIG**2*rho))","np.log1p(-pd+pd*np.exp(-.5*(d/SIG)**2)*(1+1/(2*np.pi*SIG**2*rho)))"))
for v in vs:
    if v.startswith('comb'): _,a,b=v.split('-'); pat.append(("s.lat,s.lon)<-12)","s.lat,s.lon)<-%s)"%a)); pat.append(("s.lat,s.lon)>20)","s.lat,s.lon)>%s)"%b))
s=sub(s,'exec(src)','exec(PATCH(src))'); s=sub(s,"open(f'{R0}/show/"+KIND+"_{p}","open(f'"+OUTD+"/{p}")
def PATCH(t):
    for a,b in pat: t=sub(t,a,b)
    return t
sys.argv=[KIND+'comb.py',R,p,Vl]+CTL; exec(compile(s,KIND+'comb.py','exec'))
b=out['both']; q=W[b['site']]; k_=min(int((b['best']-tg[0])/.125),len(tg)-2); f_=(b['best']-tg[k_])/.125; u,v=q.st[k_],q.st[k_+1]; xy=np.c_[q.x[u:v]*(1-f_)+q.X[u:v]*f_,q.y[u:v]*(1-f_)+q.Y[u:v]*f_]
dd,jj=tr.query(xy) if v>u else (np.zeros(0),np.zeros(0,int)); jj=jj[dd<TOL]      # detections claimed by the matched asteroids of the best date
json.dump(dict(shared=int(len(jj)-len(set(jj.tolist()))),matched=int(len(jj)),rho=float(rho),fg=float(2*np.pi*SIG**2*rho)),open(NOTE,'w'))      # expected unrelated detections within about 1.4 sigma of a prediction
