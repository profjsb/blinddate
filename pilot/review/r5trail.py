"""PROTOCOL-review5.md, check 6: both trail-length correlations on common ground. The rule fixed in advance asks for a rejected point source, a match within 6 arcsec, and comparison
stars with a false trail below 10 arcsec; the later analysis dropped the last condition and asked for 25 arcsec per hour instead. usage: r5trail.py"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,numpy as np; from scipy.stats import spearmanr
A=[z for z in json.load(open(bdpaths.RESULTS+'/trails/score.json'))['asteroids'] if 't' in z]
def comb(f):
    P={}
    for z in A:
        if f(z): P.setdefault(z['plate'],[]).append(z)
    return {p:(sum(z['t']/z['e']**2 for z in q)/sum(1/z['e']**2 for z in q),q[0]['exp'],len(q)) for p,q in P.items()}
def rep(n,P):
    t,x=(np.array([v[i] for v in P.values()]) for i in(0,1)); r=spearmanr(t,x); print('%-62s %2d plates, %2d asteroids: rank correlation %+.2f (p=%.2f), median |error| %.0f min'%(n,len(P),sum(v[2] for v in P.values()),r[0],r[1],np.median(abs(t-x))))
base=lambda z:z['dchi_star']>9 and z['off']<6; R=comb(lambda z:z['use']); F=comb(lambda z:base(z) and z['speed']>=25); print('asteroids fitted',len(A),'on',len({z['plate'] for z in A}),'plates'); rep('rule fixed in advance',R); rep('speed cut in place of the false-trail condition',F); C=set(R)&set(F); rep('  plates in both, asteroids by the first rule',{p:R[p] for p in C}); rep('  plates in both, asteroids by the speed cut',{p:F[p] for p in C}); rep('asteroids that satisfy all the conditions',comb(lambda z:z['use'] and z['speed']>=25))
SC={q['plate']:q['scale'] for r in('tb','rnd') for q in json.load(open(f'{bdpaths.DATA}/{r}/fresh/sample.json'))}; print('speed cut, plates in both rules, logged minutes',sorted(F[p][1] for p in C),'; plates only in the speed cut',sorted((F[p][1],round(SC[p])) for p in set(F)-C))
rep('speed cut, coarse plates only (over 350 arcsec/mm)',{p:v for p,v in F.items() if SC[p]>350}); rep('speed cut, finer plates only',{p:v for p,v in F.items() if SC[p]<=350}); print('coarse plates, (logged, measured):',sorted((round(v[1]),round(v[0])) for p,v in F.items() if SC[p]>350))
