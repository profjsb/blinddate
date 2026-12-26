"""PROTOCOL-review8.md, check 1, last part: places against JPL Horizons, seen from the observatory. usage: r8horizons.py step | log   (after r8score.py; asks Horizons once per case, results kept in DATA/rv8/hor)
step  at mid-step: the 12 closest asteroids on the test plates, and 12 drawn from the closest asteroid of each plate
log   at the logged time, one asteroid brighter than V_lim drawn at random on each of 36 plates: the asteroids that date the plates"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..']; import bdpaths
import json,random,subprocess,time,numpy as np, r8comb as R8; from concurrent.futures import ThreadPoolExecutor
D=bdpaths.DATA; O=D+'/rv8/hor'; os.makedirs(O,exist_ok=True); NC=12; MODE=sys.argv[1] if len(sys.argv)>1 else 'step'; SM=['rnd','tb','nw','na','mo']
def cases():
    """the closest asteroids on the test plates (one time each, brighter than V_lim), and as many at random"""
    C=json.load(open(D+'/rv8/closest.json')); best={}
    for n,t,la,lo,dl,e,p in C:
        if n not in best or dl<best[n][4]: best[n]=(n,t,la,lo,dl,e,p)
    a=sorted(best.values(),key=lambda c:c[4]); k=a[:NC]; rg=random.Random(8); return [('closest',)+c for c in k]+[('next',)+c for c in rg.sample(a[NC:],NC)]
def logged(n=36):
    """one asteroid per plate, brighter than V_lim, at the logged time (corrected for the 1926 run) and at the site of the night comb"""
    import glob; rg=random.Random(8); F=sorted(f for r in SM for f in glob.glob(f'{D}/rv8/{r}/*.json')); o=[]; rg.shuffle(F)
    for f in F:
        r,p=f.split('/')[-2],os.path.basename(f)[:-5]; q=json.load(open(f)); vl=json.load(open(f'{D}/{r}/show/win.json'))[p]['vl']; k=[a for a in q.get('at_log',[]) if a[1]<vl] if isinstance(q,dict) else []
        if k and len(o)<n: a=rg.choice(k); o.append(('logged',a[0],None,None,None,None,a[4],p))
    return o
def fill(c):
    """time, site and places of a case of logged()"""
    _,n,*_x,p=c; r=next(r for r in SM if p in json.load(open(f'{D}/{r}/show/win.json'))); V='%.3f'%json.load(open(f'{D}/{r}/show/win.json'))[p]['vl']; g=R8.setup(f'{D}/{r}',p,V,'',False); t=g['tru']+(6.5117/24 if p[:2]=='mf' and 10104<=int(p[2:])<=11002 else 0.); s=([s for s in g['W'] if bool(s.ok(np.array([t]))[0])] or g['W'][:1])[0]; tg=g['tg']; k=min(int((t-tg[0])/.125),len(tg)-2); j=next(j for j in range(s.st[k],s.st[k+1]) if str(g['N'][s.i[j]])==n); return ('logged',n,float(t),s.lat,s.lon,float(np.sqrt((s.q0[j]**2).sum())),0.,p),sky(g,s,j,(t-tg[k])/.125,t)
def ask(c):
    _,n,t,la,lo,*_r=c; f=f"{O}/{n.split()[0]}_{t:.4f}_{la}.txt"
    for k in range(4):
        if os.path.exists(f) and '$$EOE' in open(f).read(): break
        a=['curl','-s','-m','40','-o',f,'-G','https://ssd.jpl.nasa.gov/api/horizons.api']
        for q in ('format=text',"COMMAND='%s;'"%n.split()[0],"OBJ_DATA='NO'","EPHEM_TYPE='OBSERVER'","CENTER='coord@399'","COORD_TYPE='GEODETIC'","SITE_COORD='%g,%g,0'"%(lo%360,la),"TLIST='%.7f'"%t,"TIME_TYPE='UT'","QUANTITIES='1'","ANG_FORMAT='DEG'","EXTRA_PREC='YES'","CSV_FORMAT='YES'"): a+=['--data-urlencode',q]
        subprocess.run(a); time.sleep(.3+k)
    try: l=open(f).read().split('$$SOE')[1].split('$$EOE')[0].strip().split(','); return float(l[3]),float(l[4])
    except Exception: return None
def sky(g,s,j,f,t):
    """exact and interpolated places in degrees"""
    ra0,de0=g['ra0'],g['de0']; o=[]
    for ex in(True,False):
        R8.Opt.exact=ex; x,y=(np.radians(v[0]/3600) for v in R8.place(s,slice(j,j+1),np.array([f]),np.array([t]))); d0=np.radians(de0); rh=np.hypot(x,y); c_=np.arctan(rh); de=np.arcsin(np.cos(c_)*np.sin(d0)+(y*np.sin(c_)*np.cos(d0)/rh if rh else 0)); o.append((ra0+np.degrees(np.arctan2(x*np.sin(c_),rh*np.cos(d0)*np.cos(c_)-y*np.sin(d0)*np.sin(c_))),np.degrees(de)))
    R8.Opt.exact=False; return o
def ours(c):
    """exact and interpolated places (degrees) from the plate's own setup"""
    _,n,t,la,lo,dl,e,p=c; r=next(r for r in SM if p in json.load(open(f'{D}/{r}/show/win.json'))); V='%.3f'%json.load(open(f'{D}/{r}/show/win.json'))[p]['vl']; g=R8.setup(f'{D}/{r}',p,V,'',False); s=next(s for s in g['W'] if s.lat==la); tg=g['tg']; k=int(round((t-.0625-tg[0])/.125)); j=next(j for j in range(s.st[k],s.st[k+1]) if str(g['N'][s.i[j]])==n); return sky(g,s,j,.5,t)
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(8) as px:
        if MODE=='log': C,W=zip(*px.map(fill,logged()))
        else: C=cases(); W=list(px.map(ours,C))
    with ThreadPoolExecutor(4) as ex: Z=list(ex.map(ask,C))
    E={}
    for c,z,w in zip(C,Z,W):
        if z is None: print('no answer',c); continue
        a=[np.hypot(((x-z[0]+180)%360-180)*np.cos(np.radians(z[1])),y-z[1])*3600 for x,y in w]; E.setdefault(c[0],[]).append(a); print('%-8s %-26s %-9s %.2f au  exact %.2f  interpolated %.2f arcsec from Horizons'%(c[0],c[1],c[7],c[5],*a))
    for k,v in E.items(): v=np.array(v); print(k,len(v),'cases: exact median %.2f, largest %.2f; interpolated median %.2f, largest %.2f'%(np.median(v[:,0]),v[:,0].max(),np.median(v[:,1]),v[:,1].max()))
