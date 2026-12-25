"""PROTOCOL-review3.md, checks 3 to 5: night limits at a plate's own site, the reach map with the asteroid cap, and the sky survey against corrected dates and unseen plates. usage: r3sky.py   (after r3design.py)"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H+'/..',H+'/../moon']; import bdpaths
import json,re,collections,numpy as np; from scipy.stats import beta
D=bdpaths.DATA; pct=lambda k,n:'%d of %d, %.2f%% (%.2f-%.2f)'%(k,n,100*k/n,100*(beta.ppf(.025,k,n-k+1) if k else 0),100*beta.ppf(.975,k+1,n-k))
print('3. NIGHT LIMITS'); s=open(H+'/../moon/habits.py').read().split('\n'); exec('\n'.join(s[:next(k for k,l in enumerate(s) if l.startswith('k=np.arange'))]))      # exposures and hemispheres as for the Moon score
K=list(st); base=(sca<=450)&(lim>=13); amb={a for a,(n,o) in tab.items() if min(n,o)>.02*max(n+o,1) or n+o<20}; q=base&~np.isin(ser,list(amb)); print('exposures of plate scale and depth as in the tests:',base.sum(),'; series with an unsettled hemisphere:',{a:(int((base&(ser==a)).sum()),tab[a]) for a in sorted(amb) if (base&(ser==a)).any()})
for S0,A0 in((12,20),(6,10),(0,0)):
    P={k:(st[k]['sun']<-S0)&(st[k]['alt']>A0) for k in K}; anyp=np.any([P[k] for k in K],0); own=np.any([(site==k)&P[k] for k in K],0); print(f'   Sun below -{S0}, field above {A0} deg: outside at all three sites',pct((~anyp[base]).sum(),base.sum()),'; outside at their own',pct((~own[q]).sum(),q.sum()))
P={k:(st[k]['sun']<-12)&(st[k]['alt']>20) for k in K}; own=np.any([(site==k)&P[k] for k in K],0); print('   own site, by series:',{a:'%.1f%% of %d'%(100*(~own[q&(ser==a)]).mean(),(q&(ser==a)).sum()) for a in sorted(set(ser[q]),key=lambda a:-(q&(ser==a)).sum())[:12]})
print('5. SKY SURVEY'); sys.path.insert(0,H+'/../dss'); from dssshow import year
R=json.load(open(H+'/../results/dss/main.json')); key=lambda r:(r['SURVEY'],r['REGION'],r['PLATEID']); des={tuple(x) for x in json.load(open(H+'/../results/dss/design_plates.json'))}      # from r3design.py
src=open(H+'/../dss/dssfinal.py').read(); FIX={}
exec(src.split("for n,x in(('as in header'")[0]); E={r['id']:(a,b,c) for r,a,b,c in zip(g,e,e2,s)}
def rep(L,n,c):
    x=np.array([E[r['id']][c] for r in L]); w=abs(x)/np.array([E[r['id']][2] for r in L]); print('   %-44s %4d cutouts, %4d plates: median |error| %.3f yr, within 1 yr %.1f%%, within 1 sigma %.1f%%, 2 sigma %.1f%%, 3 sigma %.1f%%'%(n,len(L),len({key(r) for r in L}),np.median(abs(x)),100*(abs(x)<1).mean(),100*(w<1).mean(),100*(w<2).mean(),100*(w<3).mean()))
sh={key(r) for r in R}&des; print('   plates used in tuning',len(des),', also in the test',len(sh))
for c,n in((0,'header dates'),(1,'corrected dates')): rep(R,'all, '+n,c); rep([r for r in R if key(r) not in sh],'plates not used in tuning, '+n,c); rep([r for r in R if key(r) in sh],'plates also used in tuning, '+n,c)
