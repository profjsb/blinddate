"""Report of the header-time test (PROTOCOL-dss-time.md). usage: dssday.py HITS.json [HITS2.json ...]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,re,collections,numpy as np
from scipy.stats import poisson,beta
O=[o for f in sys.argv[1:] for o in json.load(open(bdpaths.root(f)))]; W={'day before':(-26,-22),'as logged':(-2,2),'day after':(22,26)}
def cov(o,a,b): lo,hi=o['range']; return max(0,min(b,hi)-max(a,lo))
for name,S in (('POSS-I E',('POSSI-E',)),('SERC (J, EJ, Quick-V)',('SERC-J','SERC-EJ','SERC-QV'))):
    Q=[o for o in O if o['survey'] in S]; H=[(x[0],o) for o in Q for x in o['hits']]; inw=lambda t:next((k for k,(a,b) in W.items() if a<=t<=b),None); bg=[t for t,_ in H if inw(t) is None]
    T=sum(cov(o,-36,36) for o in Q); Tw={k:sum(cov(o,a,b) for o in Q) for k,(a,b) in W.items()}; rate=len(bg)/max(T-sum(Tw.values()),1)
    print(f'\n== {name}: {len({o["id"] for o in Q})} images on {len({o["plate"] for o in Q})} plates, {len(Q)} asteroids, {len(H)} matches, {len(bg)} outside the windows ({rate:.4f} per asteroid-hour)')
    for k in W: n=sum(inw(t)==k for t,_ in H); e=rate*Tw[k]; print(f'   {k:11s} {n:4d} matches, {e:.1f} expected by chance, p = {poisson.sf(n-1,e):.1e}')
    P=collections.defaultdict(lambda:collections.defaultdict(list))
    for t,o in H:
        if inw(t): P[(o['plate'],o['date'],o['exp'])][inw(t)].append((t,o['ast'].strip(),o['V']))
    V=collections.Counter(); conf=[]
    for p,d in P.items():
        v=next(iter(d)) if len(d)==1 else 'mixed'; V[v]+=1
        if v!='mixed':
            a=d[v]; two=any(x[1]!=y[1] and abs(x[0]-y[0])<.25 for x in a for y in a)
            if two: conf.append((v,p,a))
    print('   plates:',dict(V),'| confirmed by two asteroids:',dict(collections.Counter(c[0] for c in conf)))
    n1,n0=V['day after'],V['as logged']; print('   share a day early: %d of %d = %.0f%% (%.0f-%.0f%%)'%(n1,n1+n0,100*n1/max(n1+n0,1),*(100*(beta.ppf(.025,n1,n0+1) if n1 else 0),100*(beta.ppf(.975,n1+1,n0) if n0 else 1))))
    R=[]
    for t,o in H:
        k=inw(t)
        if k in('as logged','day after'):
            m=int(re.search(r'T\d+:(\d+)',o['date'])[1]); d=(t-(24 if k=='day after' else 0))*60; R.append((d-o['exp']/2,d+m-.6*m-o['exp']/2,d,d+.4*m))
    if R:
        R=np.array(R)
        for i,l in enumerate(('header is start, read hh:mm','header is start, read hh.hh','header is middle, read hh:mm','header is middle, read hh.hh')): x=R[:,i]; print('   %-30s median %+6.1f min, typical scatter %.1f min'%(l,np.median(x),1.4826*np.median(abs(x-np.median(x)))))
    for v,p,a in sorted(conf,key=lambda c:c[1])[:60]: print('     ',p,v,[(round(x[0],2),x[1],x[2]) for x in a])
