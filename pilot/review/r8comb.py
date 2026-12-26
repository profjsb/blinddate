"""PROTOCOL-review8.md, checks 1 to 4, on one plate: the strictly blind full pipeline under six settings, from one setup of rvcomb.py for the real search and each reflection.
  base    nothing changed (must reproduce the saved result)
  exact   asteroid places from the vector to Earth's center, interpolated, with the observatory's place added at the trial time
  near12  an asteroid within 12 arcsec of a detection that DASCH assigns to a star, and with no free detection within 12 arcsec, counts neither way; near24 the same with 24 arcsec
  blue    templates without filtered training plates (r8blue.py)
  all     exact, near12 and blue together
usage: r8comb.py OUT R plate Vlim [-only base,exact,...]   writes OUT/<test>/<plate>.json"""
import os,sys; H_=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H_,H_+'/..']; import bdpaths
import json,types,numpy as np, r8blue as B8
class Opt: exact=False; near=0.
def places(q0,q1,f,t,s,Re,tan,ra0):
    """tangent-plane place (arcsec) at times t of bodies whose geocentric vectors (au) are q0 and q1 at the ends of a step, f of the way through it, seen from site s"""
    th=np.radians((280.46061837+360.98564736629*(t-2451545.)+s.lon)%360); la=np.radians(s.lat); f=np.asarray(f)[...,None] if np.ndim(f) else f; th=np.broadcast_to(th,(len(q0),))
    q=q0*(1-f)+q1*f-Re*np.c_[np.cos(la)*np.cos(th),np.cos(la)*np.sin(th),np.full(len(q0),np.sin(la))]; u=q/np.sqrt((q*q).sum(1))[:,None]; ra=np.degrees(np.arctan2(u[:,1],u[:,0])); return tan((ra-ra0+180)%360-180+ra0,np.degrees(np.arcsin(u[:,2])))
def place(s,g,f,t):
    G=s.G8
    if Opt.exact: return places(s.q0[g],s.q1[g],f,t,s,G['Re'],G['tan'],G['ra0'])
    return s.x[g]*(1-f)+s.X[g]*f,s.y[g]*(1-f)+s.Y[g]*f
def chance(s,pd,x,y,d):
    """chance of detection, set to zero for an asteroid hidden by a cataloged star: it then counts neither for nor against"""
    if not Opt.near or not len(x): return pd
    e,_=s.G8['STAR'].query(np.c_[x,y],distance_upper_bound=Opt.near); return np.where((e<Opt.near)&(d>=12.),0.,pd)
def sub(s,a,b,n=1): assert s.count(a)==n,(a,s.count(a)); return s.replace(a,b)
SRC=open(H_+'/rvcomb.py').read(); CUT="exec(compile(s,KIND+'comb.py','exec'))"; assert SRC.count(CUT)==1
PAT=[("if x[4]: ncat+=k not in D; D[k]=None","if x[4]: ncat+=k not in D; D[k]=None; ST8[k]=(float(x[2]),float(x[3]))"),
     ("k,i,x,y,v=K[o],I[o],x[o],y[o],VV[o]","k,i,x,y,v=K[o],I[o],x[o],y[o],VV[o]; Q8=Q[o]"),
     ("s.st=np.searchsorted(s.k,np.arange(len(tg)+1));","s.q0,s.q1=Q8[g],Q8[g+1]; s.G8=G8; s.st=np.searchsorted(s.k,np.arange(len(tg)+1));"),
     ("x=s.x[a:b]*(1-f)+s.X[a:b]*f; y=s.y[a:b]*(1-f)+s.Y[a:b]*f; d,j=tr.query(np.c_[x,y]); pd=s.pd[a:b];","x,y=R8.place(s,slice(a,b),f,t); d,j=tr.query(np.c_[x,y]); pd=R8.chance(s,s.pd[a:b],x,y,d);")]
GRID=("x=s.x[g]*(1-f[e])+s.X[g]*f[e]; y=s.y[g]*(1-f[e])+s.Y[g]*f[e]; d,_=tr.query(np.c_[x,y],distance_upper_bound=40); d=np.minimum(d,40); pd=s.pd[g]","x,y=R8.place(s,g,f[e],tf[i][e]); d,_=tr.query(np.c_[x,y],distance_upper_bound=40); d=np.minimum(d,40); pd=R8.chance(s,s.pd[g],x,y,d)")
class NP(types.ModuleType):
    def __getattr__(s,k): return getattr(np,k)
    def savez(s,f,**k): MEM[f]=k
    def load(s,f,*a,**k): return MEM[f] if f in MEM else np.load(f,*a,**k)
MEM={}
def setup(R,p,V,c,blue):
    """ltcomb.py up to its scoring; returns its variables. blue: new curves, kept in memory, else the stored strictly blind ones"""
    s=SRC.split(CUT)[0]; s=sub(s,"s=sub(s,'exec(src)','exec(PATCH(src))')","pat+=PAT8; s=sub(s,'exec(src)','exec(PATCH(src))')")
    if blue: a="sub(open(M.__file__).read(),cut,'')"; s=sub(s,a,'B8.patch(m,'+a+')')
    me=sys.modules[__name__]; g=dict(__name__='x',__file__=H_+'/rvcomb.py',PAT8=list(PAT),B8=B8,R8=me,ST8={}); g['G8']=g; sys.argv=['rvcomb.py',bdpaths.DATA+'/rv4' if not blue else bdpaths.DATA+'/rv8/none',R,p,V,'lt','blind']+(['-ctl',c] if c else [])
    exec(compile(s,'rvcomb.py','exec'),g); t=g['s']; k="out=dict(plate=p,ctl=CT"; t=sub(t[:t.index(k)],*GRID); t=sub(t,"import ltpuls\n","STAR=__import__('r8comb').startree(ST8,tan,CT); import ltpuls\nnp=FNP\n" if blue else "STAR=__import__('r8comb').startree(ST8,tan,CT); import ltpuls\n"); g['FNP']=NP('numpy')
    if blue: t=t.replace('os.path.exists(vf)','(vf in MEM)').replace('os.path.exists(ef)','(ef in MEM)'); g['MEM']=MEM
    exec(compile(t,'ltcomb.py','exec'),g); return g
def startree(S,tan,CT):
    """tree of the detections assigned to stars, reflected with the rest of the image"""
    from scipy.spatial import cKDTree
    a=np.array(list(S.values())).reshape(-1,2); x,y=tan(a[:,0],a[:,1]); return cKDTree(np.c_[-x if CT in('mirror','rot') else x,-y if CT in('flip','rot') else y])
def run(g,exact,near,c,p):
    Opt.exact,Opt.near=exact,near; g['AG']=np.array([g['agrid'](s) for s in g['W']]); g['ANY']=np.isfinite(g['AG']).any(0)
    if not c: r=g['solve'](g['VL']); r.pop('top',None); r['matches']=r['matches'][:8]; return r
    tf,LV=g['tf'],g['LV']; rg=np.random.default_rng(sum(map(ord,p+c))); lo=int(20/g['ST']); o=[]
    for _ in range(5): o.append(g['solve'](np.sum([np.roll(l,int(rg.integers(lo,max(lo+1,len(tf)-lo)))) for l in LV],axis=0) if len(LV) else np.zeros(len(tf)),False)['peak'])
    return o
def main(OUT,R,p,V,only=None):
    MODES=dict(base=(False,0.,False),exact=(True,0.,False),near12=(False,12.,False),near24=(False,24.,False),blue=(False,0.,True),all=(True,12.,True)); M=[m for m in MODES if not only or m in only]; r=os.path.basename(R); o=dict(plate=p,modes={m:dict(null=[]) for m in M})
    for c in('','mirror','flip','rot'):
        for bl in(False,True):
            ms=[m for m in M if MODES[m][2]==bl]
            if not ms: continue
            B8.LOG.clear(); B8.COUNT.clear(); g=setup(R,p,V,c,bl)
            for m in ms:
                z=run(g,*MODES[m][:2],c,p)
                if c: o['modes'][m]['null']+=z
                else: o['modes'][m]['real']=z; o['modes'][m]['stars']=[(n,t) for n,t,_ in g['info']]
            if not c and bl: o['template']={k:list(v) for k,v in B8.LOG.items()}; o['training']=dict(B8.COUNT)
            if not c and not bl:      # interpolation error and what is seen near stars, from the stored setup
                tg=g['tg']; E=[]; tru=g['tru']+(6.5117/24 if p[:2]=='mf' and 10104<=int(p[2:])<=11002 else 0.); L=[s for s in g['W'] if bool(s.ok(np.array([tru]))[0])] or g['W'][:1]
                for s in g['W']:
                    if not len(s.k): continue
                    t=tg[s.k]+.0625; Opt.exact=True; a=np.c_[place(s,slice(None),np.full(len(t),.5),t)]; Opt.exact=False; b=np.c_[place(s,slice(None),np.full(len(t),.5),t)]; e=np.hypot(*(a-b).T); dl=np.sqrt((s.q0**2).sum(1)); j=np.argsort(dl)[:1]; E.append((e,dl)); o.setdefault('closest',[]).append([str(g['N'][s.i[j[0]]]),float(t[j[0]]),s.lat,s.lon,float(dl[j[0]]),float(e[j[0]])])
                e=np.concatenate([x[0] for x in E]) if E else np.zeros(1); dl=np.concatenate([x[1] for x in E]) if E else np.ones(1); o['interp']=dict(n=len(e),q=[float(x) for x in np.quantile(e,[.5,.95,.99,1])],over1=float((e>1).mean()),over2=float((e>2).mean()),over4=float((e>4).mean()),dist=[float(dl.min()),float(np.median(dl))])
                if tg[0]<tru<tg[-1]:
                    s=L[0]; k=min(int((tru-tg[0])/.125),len(tg)-2); f=(tru-tg[k])/.125; a,b=s.st[k],s.st[k+1]
                    if b>a: Opt.exact=True; x,y=place(s,slice(a,b),f,tru); Opt.exact=False; x1,y1=place(s,slice(a,b),f,tru); d,_=g['tr'].query(np.c_[x,y]); q,_=g['STAR'].query(np.c_[x,y]); o['at_log']=[[str(g['N'][s.i[a+n]]),float(s.v[a+n]),float(d[n]),float(q[n]),float(np.hypot(x[n]-x1[n],y[n]-y1[n]))] for n in range(b-a)]
    d=f'{OUT}/{r}/lt_blind'; os.makedirs(d,exist_ok=True); json.dump(o,open(f'{OUT}/{r}/{p}.json','w')); open(f'{d}/{p}_rot.json','w').write('{}')      # marker for r5run.py
if __name__=='__main__':
    sys.modules['r8comb']=sys.modules['__main__']; a=sys.argv[1:]; main(*a[:4],only=a[a.index('-only')+1].split(',') if '-only' in a else None)
