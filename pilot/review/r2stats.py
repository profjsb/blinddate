"""PROTOCOL-review2.md, checks 1 (mf10584), 5 and 6, and the check of every corrected time. usage: r2stats.py"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,re,itertools,math,numpy as np; from scipy.stats import beta; from datetime import datetime
D=bdpaths.DATA; L=lambda f:json.load(open(f)); S={r:L(f'{D}/{r}/fresh/sample.json') for r in('rnd','tb','nw','na','mo')}; cp=lambda k,n:(100*(beta.ppf(.025,k,n-k+1) if k else 0),100*(beta.ppf(.975,k+1,n-k) if k<n else 1))
print('1. mf10584, summed score at +6.51 h minus at the logged time:')
from astropy.time import Time; tru=Time(L(D+'/rnd/show/plates.json')['mf10584'][2].rstrip('Z')).jd
for n,d in(('original',D+'/rnd/show'),('strictly blind',D+'/rv/rnd/lt_blind')):
    for k in('ltp','lte'): z=np.load(f'{d}/{k}_mf10584.npz'); t=float(z['tf0'])+np.arange(z['LV'].shape[1])/144; s=z['LV'].sum(0); print(f'   {n:15s} {k} {z["LV"].shape[0]} stars: {np.interp(tru+6.51/24,t,s)-np.interp(tru,t,s):+.1f}; best within 12 h at {24*(t[(abs(t-tru)<.5)][int(np.argmax(s[abs(t-tru)<.5]))]-tru):+.2f} h')
print('5a. Logged night first, by field: asteroids alone -> with variables')
def first(r,kind):
    o={}
    for q in S[r]:
        f=f"{D}/moon/mo/moon_none/{q['plate']}.json" if r=='mo' else f"{D}/rv/{r}/lt_blind/{q['plate']}.json"
        if not os.path.exists(f): o[q['plate']]=(q['field'],0,0,0); continue
        d=L(f); o[q['plate']]=(q['field'],*(int(d[k] is not None and d[k].get('rank_log',-9)==0) for k in('ast_only','ast_pul','both')))
    return o
def flip(dl):
    dl=[x for x in dl if x]; n=len(dl); T=sum(dl); a=[sum(s*x for s,x in zip(c,dl)) for c in itertools.product((1,-1),repeat=n)]; return sum(abs(x)>=abs(T) for x in a)/len(a) if n else 1.
def cmp(rs,a,b,name):
    F={}; g=l=0
    for r in rs:
        for f,*v in first(r,0).values(): F.setdefault(r+f,[]).append(v[b]-v[a]); g+=v[b]>v[a]; l+=v[b]<v[a]
    dl=[sum(v) for v in F.values()]; m=g+l; mc=min(1,2*sum(math.comb(m,i) for i in range(min(g,l)+1))/2**m) if m else 1; print(f'   {name}: gained {g}, lost {l}; fields changed {[x for x in dl if x]} of {len(dl)}; by plate p={mc:.3f}, by field (sign flip) p={flip(dl):.3f}')
cmp(('nw',),0,2,'Test 3, asteroids -> all variables'); cmp(('tb',),0,2,'Test 2'); cmp(('na',),0,2,'Test 4'); cmp(('mo',),0,2,'Test 5'); cmp(('nw','na','mo'),0,2,'Tests 3-5, the final method, all blind'); cmp(('tb','nw'),0,2,'Tests 2+3'); cmp(('rnd','tb','nw','na'),0,2,'Tests 1-4'); cmp(('tb',),1,2,'Test 2, + eclipsing'); cmp(('nw',),1,2,'Test 3, + eclipsing')
print('5b. Logged date inside the search window'); tot={}
for r in S:
    pm=L(f'{D}/{r}/show/pmr.json'); 
    for q in S[r]:
        z=pm.get(q['plate']); 
        if z: tot.setdefault(r+q['field'],[]).append((z['log_in'],abs(z['err'])/z['sig'],z['err']/z['sig']))
n=sum(map(len,tot.values())); k=sum(x[0] for v in tot.values() for x in v); f=len(tot); a=np.array([x[2] for v in tot.values() for x in v]); fm=np.array([np.mean([x[2] for x in v]) for v in tot.values()]); print(f'   {k} of {n} plates, {f} fields; miss rate up to {100*(1-.025**(1/n)):.1f}% by plate, {100*(1-.025**(1/f)):.1f}% by field; largest |error|/sigma {abs(a).max():.2f}; rms {np.sqrt((a**2).mean()):.2f}; beyond 1, 2 sigma: {100*(abs(a)>1).mean():.0f}%, {100*(abs(a)>2).mean():.0f}%')
v=[np.array([x[2] for x in q]) for q in tot.values() if len(q)>1]; N=sum(map(len,v)); gm=np.concatenate(v).mean(); K=len(v); MB=sum(len(q)*(q.mean()-gm)**2 for q in v)/(K-1); MW=sum(((q-q.mean())**2).sum() for q in v)/(N-K); n0=N/K; print(f'   errors within a field: intraclass correlation {(MB-MW)/(MB+(n0-1)*MW):.2f}'); rg=np.random.default_rng(1); A=np.concatenate(v); sz=[len(q) for q in v]
def icc(A): 
    i=np.split(A,np.cumsum(sz)[:-1]); B=sum(len(q)*(q.mean()-A.mean())**2 for q in i)/(K-1); W=sum(((q-q.mean())**2).sum() for q in i)/(N-K); return (B-W)/(B+(n0-1)*W)
print('   permuted: p = %.4f'%np.mean([icc(rg.permutation(A))>=icc(A) for _ in range(4000)]))
print('5c. Predicted and observed on Tests 4 and 5 (success model fixed before both)'); O={}
for r in('na','mo'):
    for q in S[r]:
        m=.816*q['nexp']; e=math.exp(-m); pr=.417*m*e+.923*(1-e-m*e); f=(lambda c:f"{D}/rv/na/lt_blind/{q['plate']}{c}.json") if r=='na' else (lambda c:f"{D}/moon/mo/moon_none/{q['plate']}{c}.json"); d=L(f('')); b=d['both']; top=max(x[0] for c in('_mirror','_flip','_rot') for x in L(f(c))['null']); O[q['plate']]=(pr,b['margin']>=4 and b['nmatch']>=1 and b['peak']>=top and abs(b['minus_log'])<.5,r)
for lo,hi in((0,.2),(.2,.5),(.5,.75),(.75,1)): x=[o for o in O.values() if lo<=o[0]<hi]; print(f'   predicted {lo:.2f}-{hi:.2f}: {len(x)} plates, expected {sum(o[0] for o in x):.1f}, right {sum(o[1] for o in x)} ({cp(sum(o[1] for o in x),len(x))[0]:.0f}-{cp(sum(o[1] for o in x),len(x))[1]:.0f}%)')
print('   all: expected %.1f +- %.1f, right %d of %d'%(sum(o[0] for o in O.values()),math.sqrt(sum(o[0]*(1-o[0]) for o in O.values())),sum(o[1] for o in O.values()),len(O)))
print('6. Telescope sample, |error| in yr'); Q=L(bdpaths.RESULTS+'/mf/sample_mf.json'); T={k:v for k,v in L(bdpaths.RESULTS+'/mf/tiles_mf.json').items()}; G={}
for q in Q: G.setdefault(q['group'],{}).setdefault(q['field'],[]).append(abs(T[q['plate']]['err']))
al=lambda g:np.concatenate(list(map(np.array,G[g].values()))); print('  ',{g:(len(al(g)),round(float(np.median(al(g))),2),{f:np.round(np.median(v),2) for f,v in G[g].items()}) for g in G}); FS=sorted({q['field'] for q in Q})
def dif(a,b,name):
    fs=[f for f in FS if f in G[a] and f in G[b]]; pt=np.median(np.concatenate([G[a][f] for f in fs]))-np.median(np.concatenate([G[b][f] for f in fs])); bt=[]
    for _ in range(4000): c=rg.choice(len(fs),len(fs)); x=[np.concatenate([rg.choice(G[g][fs[i]],len(G[g][fs[i]])) for i in c]) for g in(a,b)]; bt.append(np.median(x[0])-np.median(x[1]))
    print(f'   {name}: {pt:+.2f} yr, 95% interval {np.quantile(bt,.025):+.2f} to {np.quantile(bt,.975):+.2f} ({len(fs)} shared fields)')
dif('MF far','MF near','MF off-centre minus centred'); dif('MF far','Other far','MF off-centre minus other telescopes')
print('12. Corrected minus logged time, catalog and table'); R=list(csv.DictReader(open(bdpaths.RESULTS+'/mf/mf1926_corrected_times.csv'))); e=[(datetime.fromisoformat(r['corrected_mid_ut'])-datetime.fromisoformat(r['logged_mid_ut'])).total_seconds() for r in R if r['corrected_mid_ut']]; print(f'   catalog: {len(e)} times, offsets {min(e)/60:.2f} to {max(e)/60:.2f} min; without a corrected time: {[r["plate"] for r in R if not r["corrected_mid_ut"]]}')
tex=open(bdpaths.PAPER+'/blinddate.tex').read(); c=re.findall(r'(1[01]\d{3}(?:/\d+)?)(?:\$\^(?:\w|\{\\\w+\})\$)? & (\d\d-\d\d \d\d:\d\d) & (\d\d-\d\d \d\d:\d\d|---)',tex); o={}; cnt={}
for r in R: cnt[r['plate']]=cnt.get(r['plate'],0)+1
from datetime import timedelta
hm=lambda t:(datetime.fromisoformat(t)+timedelta(seconds=30)).strftime('%m-%d %H:%M') if t else '---'
want={r['plate'][2:]+('/%d'%(int(r['exposure'])+1) if cnt[r['plate']]>1 else ''):(hm(r['logged_mid_ut']),hm(r['corrected_mid_ut'])) for r in R}; got={a:(b,d) for a,b,d in c}; print(f'   table: {len(got)} rows, {len(want)} in the catalog, rows that differ: {[k for k in want if got.get(k)!=want[k]]}')
