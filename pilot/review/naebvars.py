"""nwebvars.py for the sample of PROTOCOL-review.md, part C. Eclipsing binaries on each plate under PROTOCOL-eclipsing.md, and their DASCH light curves. Writes R/show/ebvars.json; light curves go to eb/lc (shared). usage: ebvars.py list|fetch"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,os,time,csv,subprocess,glob,numpy as np
from concurrent.futures import ThreadPoolExecutor
S=bdpaths.DATA; CAP={'EA':25,'EB':10,'EW':25}; B='https://api.starglass.cfa.harvard.edu/public/dasch/dr7/'; os.makedirs(S+'/eb/lc',exist_ok=True)
def cls(t):
    if ':' in t or '|' in t: return None
    t=t.split('/')[0].split('+')[0].strip(); return t if t in CAP else None
def cat(ra,de):
    L=[]
    for l in open(f'{S}/eb/cat/{round(ra,2)}_{round(de,2)}.tsv',errors='ignore'):
        f=[x.strip() for x in l.rstrip('\n').split('\t')]
        if len(f)<11 or not f[0].isdigit(): continue
        k=cls(f[2])
        try: mx=float(f[3]); mn=float(f[4]); a=mn if f[6]=='Y' or f[5]=='Y' and mn<5 else mn-mx; P=float(f[7]); r=float(f[9]); d=float(f[10])
        except ValueError: continue
        if k and a>=.5 and P>0: L.append((mx,f[1],k,r,d,P,a))
    return L
SPAN={'mc35264':(6.2,4.8),'i30090':(8.2,10.2),'rh05820':(12.,12.)}; ALL={}
def post(u,d,o):
    for k in range(7):
        try:
            r=json.load(open(o))
            if isinstance(r,list): return r
        except Exception: pass
        subprocess.run(['curl','-s','-m','50','-X','POST',B+u,'-H','content-type: application/json','-d',json.dumps(d),'-o',o]); time.sleep(.3+2*k)
    return None
def go(v):
    t=v['name'].replace(' ','_').replace('/','_'); q=post('querycat',dict(refcat='atlas',ra_deg=v['ra'],dec_deg=v['dec'],radius_arcsec=8),f'{S}/eb/lc/{t}.cat')
    if not q or len(q)<2: v['n']=0 if q is not None else -1; return
    c=min(csv.DictReader(q),key=lambda r:float(r['dra_asec'] or 9)**2+float(r['ddec_asec'] or 9)**2-.5*float(r['num_matches'] or 0)/100); v['ref']=c['ref_number']
    r=post('lightcurve',dict(refcat='atlas',ref_number=int(c['ref_number']),gsc_bin_index=int(c['gsc_bin_index'])),f'{S}/eb/lc/{t}.json'); v['n']=len(r)-1 if r else -1
SETS={}
for R in('na',):
    if R=='.': Q=[dict(plate=p,ra=v[0],dec=v[1],lim=float(v[4]),w=SPAN[p][0],h=SPAN[p][1]) for p,v in json.load(open(S+'/show/plates.json')).items()]
    else: Q=json.load(open(f'{S}/{R}/fresh/sample.json'))
    W={}
    for q in Q:
        s={}
        for k in CAP:
            L=sorted(x for x in cat(q['ra'],q['dec']) if x[2]==k and abs((x[3]-q['ra']+180)%360-180)*np.cos(np.radians(x[4]))<q['w']/2 and abs(x[4]-q['dec'])<q['h']/2 and x[0]+x[6]/2<float(q['lim'])-1)[:CAP[k]]; s[k]=len(L)
            for x in L: W.setdefault(x[1],dict(name=x[1],type=k,ra=x[3],dec=x[4],P=x[5],amp=x[6],max=x[0],plates=[]))['plates'].append(q['plate'])
        if sys.argv[1]=='list': print(R,q['plate'],s)
    SETS[R]=W
    for n,v in W.items(): ALL.setdefault(n,v)
print({R:len(W) for R,W in SETS.items()},'distinct',len(ALL),flush=True)
if sys.argv[1]=='fetch':
    t=time.time(); n=0
    with ThreadPoolExecutor(4) as ex:
        for _ in ex.map(go,ALL.values()):
            n+=1
            if n%100==0: print(n,round(time.time()-t),flush=True)
    for R,W in SETS.items():
        V=[dict(v,n=ALL[n].get('n',-1),ref=ALL[n].get('ref')) for n,v in W.items()]; json.dump([v for v in V if v['n']>0],open(f'{S}/{R}/show/ebvars.json','w'),indent=0); print(R,'with curves',sum(v['n']>0 for v in V),'none',sum(v['n']==0 for v in V),'failed',sum(v['n']<0 for v in V))
