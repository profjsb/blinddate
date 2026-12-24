"""Planned comparisons of PROTOCOL-limit.md, written before any new plate was dated. Reads lt (full method), lp (no eclipsing binaries), eb (no brightness limit). usage: nwreport.py S"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,os,collections,numpy as np
from astropy.time import Time
from scipy.stats import beta,binomtest
S=bdpaths.arg(); R=S+'/nw'; Q=json.load(open(R+'/fresh/sample.json')); PL=json.load(open(R+'/show/plates.json')); C3=('mirror','flip','rot')
def cp(k,n): return (0. if k==0 else beta.ppf(.025,k,n-k+1),1. if k==n else beta.ppf(.975,k+1,n-k)) if n else (0,1)
def ans(k,p,R=R):
    try: b=json.load(open(f'{R}/show/{k}_{p}.json'))['both']; top=max(x[0] for c in C3 for x in json.load(open(f'{R}/show/{k}_{p}_{c}.json'))['null'])
    except FileNotFoundError: return '-',None,-9
    ok=b['margin']>=4 and b['nmatch']>=1 and b['peak']>=top; return (('RIGHT' if abs(b.get('minus_log',99))<=.5 else 'WRONG') if ok else '-'),b,b.get('rank_log',-9)
N={'lt':'full method','lp':'without eclipsing binaries','eb':'without the brightness limit'}; A={k:{q['plate']:ans(k,q['plate']) for q in Q} for k in N}
for k,n in N.items():
    v=[a[0] for a in A[k].values()]; r,w=v.count('RIGHT'),v.count('WRONG'); print('%-30s right %d (%.0f-%.0f%%) wrong %d of %d (up to %.0f%%) no answer %d | logged night first on %d'%(n,r,*(100*x for x in cp(r,30)),w,r+w,100*cp(w,r+w)[1],30-r-w,sum(a[2]==0 for a in A[k].values())))
for k in('lp','eb'):
    for t,f in(('right answers',lambda a:a[0]=='RIGHT'),('logged night first',lambda a:a[2]==0)):
        g=[p for p in A['lt'] if f(A['lt'][p]) and not f(A[k][p])]; l=[p for p in A['lt'] if f(A[k][p]) and not f(A['lt'][p])]; print(f'  full method against "{N[k]}", {t}: gained',g,'lost',l,'p = %.3f'%(binomtest(len(g),len(g)+len(l)).pvalue if g or l else 1))
print('changed or wrong:');
for p in A['lt']:
    if len({A[k][p][0] for k in N})>1 or 'WRONG' in [A[k][p][0] for k in N]: print('  ',p,{k:(A[k][p][0],round(A[k][p][1]['margin'],1),A[k][p][1]['nmatch'],round(A[k][p][1].get('minus_log',99),3)) for k in N})
# pooled with the second test, pulsating stars only
o=[ans('tb',q['plate'],S+'/tb')[0] for q in json.load(open(S+'/tb/fresh/sample.json'))]+[a[0] for a in A['lp'].values()]; r,w=o.count('RIGHT'),o.count('WRONG'); print('asteroids + pulsating stars, both tests: right %d of 60 (%.0f-%.0f%%), wrong %d of %d (%.1f-%.0f%%)'%(r,*(100*x for x in cp(r,60)),w,r+w,*(100*x for x in cp(w,r+w))))
# stars dropped by the limit, and gain at the logged time by type
W=json.load(open(R+'/show/win.json')); K=collections.defaultdict(list); D=collections.defaultdict(list); out=[]
def rd(f): z=np.load(f); return z['LV'],json.loads(str(z['info'])),float(z['tf0'])
for p in W:
    if not os.path.exists(f'{R}/show/lte_{p}.npz'): continue
    t=Time(PL[p][2].rstrip('Z')).jd
    for a,b in(('ltp','tbv'),('lte','ebv')):
        L,I,t0=rd(f'{R}/show/{a}_{p}.npz'); M,J,_=rd(f'{R}/show/{b}_{p}.npz') if os.path.exists(f'{R}/show/{b}_{p}.npz') else ([],[],0); tf=t0+np.arange(L.shape[1])/144.; kept={i[0] for i in I}
        if not tf[0]<=t<=tf[-1]: out.append(p); continue
        g=lambda l:float(np.interp(t,tf,l)-np.log(np.exp(l.astype(float)).mean()))
        for l,i in zip(L,I): K[i[1]].append(g(l))
        for l,i in zip(M,J):
            if i[0] not in kept: D[i[1]].append((round(g(l),2),p,i[0]))
print('logged date outside the window:',sorted(set(out)))
for k,v in K.items(): v=np.array(v); print('%-5s used %3d, gain at the logged time %+.2f +- %.2f'%(k,len(v),v.mean(),v.std()/len(v)**.5))
print('dropped by the limit:',{k:(len(v),round(float(np.mean([x[0] for x in v])),2)) for k,v in D.items()},sorted(x for v in D.values() for x in v)[:6])
