"""Light curves for the catalogued variables that fall on each sampled plate (searched area only).
Rule: VSX type M, RRAB, RRC or HADS, amplitude >= 0.5 mag, mean (Mira: maximum) at least 1 mag above the plate limit; brightest CAP per class.
Writes R/show/vars.json and R/show/lc/ in the layout varclock.py reads. Resumable. usage: tbvars.py R [workers] [list]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,subprocess,csv,os,time,numpy as np
from concurrent.futures import ThreadPoolExecutor
R=bdpaths.root(sys.argv[1]); NW=int(sys.argv[2]) if len(sys.argv)>2 else 6; B='https://api.starglass.cfa.harvard.edu/public/dasch/dr7/'; CAP={'M':15,'RRAB':25,'RRC':10,'HADS':5}
Q=json.load(open(R+'/fresh/sample.json')) if os.path.exists(R+'/fresh/sample.json') else json.load(open(R+'/sample.json')); os.makedirs(R+'/show/lc',exist_ok=True)
def catalog(R,types=CAP):
    C={}
    for k in types:
        L=[]
        for l in open(f'{R}/dens/v_{k}.tsv',errors='ignore'):
            if not l.lstrip()[:1].isdigit(): continue
            f=[x.strip() for x in l.rstrip('\n').split('\t')]
            try: mx=float(f[3]); ra=float(f[8]); de=float(f[9]); mn=float(f[4]); a=mn if f[6]=='Y' else mn-mx; per=float(f[7])
            except ValueError: continue
            if a>=.5 and per>0: L.append((mx,f[1],ra,de,per,a))
        C[k]=(L,np.array([(x[0],x[2],x[3],x[5]) for x in L]))
    return C
def onplate(C,k,ra,de,w,h,lim):
    L,A=C[k]; d=(A[:,1]-ra+180)%360-180; i=np.where((abs(d*np.cos(np.radians(A[:,2])))<w/2)&(abs(A[:,2]-de)<h/2)&(A[:,0]+(A[:,3]/2 if k!='M' else 0)<lim-1))[0]
    return sorted((L[j] for j in i))[:CAP[k]]
def post(u,d,o):
    for k in range(7):
        try:
            r=json.load(open(o))
            if isinstance(r,list): return r
        except Exception: pass
        subprocess.run(['curl','-s','-m','50','-X','POST',B+u,'-H','content-type: application/json','-d',json.dumps(d),'-o',o]); time.sleep(.3+2*k)
    return None
def go(v):
    t=v['name'].replace(' ','_').replace('/','_'); q=post('querycat',dict(refcat='atlas',ra_deg=v['ra'],dec_deg=v['dec'],radius_arcsec=8),f'{R}/show/lc/{t}.cat')
    if not q or len(q)<2: v['n']=0; return
    c=min(csv.DictReader(q),key=lambda r:float(r['dra_asec'] or 9)**2+float(r['ddec_asec'] or 9)**2-.5*float(r['num_matches'] or 0)/100); v['ref']=c['ref_number']
    r=post('lightcurve',dict(refcat='atlas',ref_number=int(c['ref_number']),gsc_bin_index=int(c['gsc_bin_index'])),f'{R}/show/lc/{t}.json'); v['n']=len(r)-1 if r else -1
if __name__=='__main__':
    C=catalog(R); W={}
    for q in Q:
        s=[]
        for k in CAP:
            L=onplate(C,k,q['ra'],q['dec'],q['w'],q['h'],q['lim']); s.append(len(L))
            for x in L: W.setdefault(x[1],dict(name=x[1],type=k,ra=x[2],dec=x[3],P=x[4],amp=x[5],max=x[0],plates=[]))['plates'].append(q['plate'])
        if 'list' in sys.argv: print(q['plate'],dict(zip(CAP,s)))
    print(len(W),'distinct variables',flush=True)
    if 'list' in sys.argv: sys.exit()
    t=time.time(); n=0
    with ThreadPoolExecutor(NW) as ex:
        for _ in ex.map(go,W.values()):
            n+=1
            if n%50==0: print(n,round(time.time()-t),flush=True)
    V=list(W.values()); json.dump([v for v in V if v['n']>0],open(R+'/show/vars.json','w'),indent=0); print('done',len(V),'with curves',sum(v['n']>0 for v in V),'no catalogue star',sum(v['n']==0 for v in V),'failed',sum(v['n']<0 for v in V),round(time.time()-t),'s')
