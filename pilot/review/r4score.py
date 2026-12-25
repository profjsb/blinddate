"""Score PROTOCOL-review4.md, checks 2 and 3, from the runs of r4run.py. usage: r4score.py"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,math,collections,numpy as np; from scipy.stats import wilcoxon
D=bdpaths.DATA; L=lambda f:json.load(open(f)); N={'rnd':'Test 1','tb':'Test 2','nw':'Test 3','na':'Test 4','mo':'Test 5'}; C3=('mirror','flip','rot'); SH=('5','-5','10','-10','15','-15'); USE=('5','-10','15'); P=[]
for r in N:
    for q in L(f'{D}/{r}/fresh/sample.json'):
        p=q['plate']; f=f'{D}/rv4/{r}/{p}.json'
        if not os.path.exists(f): continue
        m=lambda c='':L(f'{D}/moon/mo/moon_none/{p}{c}.json' if r=='mo' else f'{D}/rv/{r}/lt_blind/{p}{c}.json'); P.append(dict(r=r,p=p,b=m()['both'],ref=[x for c in C3 for x in m('_'+c)['null']],new=L(f),vl=L(f'{D}/{r}/show/win.json')[p]['vl']))
print('plates',len(P)); v=np.array([q['new']['cells'][2]/q['new']['cells'][1] for q in P if q['new']['cells']]); print('2. unmatched detections in 20 arcmin cells, variance over mean: median %.1f, 5%%-95%% %.1f-%.1f (1 for a random scatter)'%(np.median(v),*np.quantile(v,[.05,.95])))
dis=lambda q,S=SH:[x for k in S for x in q['new']['null'][k]]; md=np.array([np.median([x[0] for x in dis(q)])-np.median([x[0] for x in q['ref']]) for q in P]); mx=np.array([max(x[0] for x in dis(q,USE))-max(x[0] for x in q['ref']) for q in P])
print('   peak score, displaced minus reflected: medians of a plate, over plates median %+.2f (5%%-95%% %+.2f to %+.2f), Wilcoxon p=%.2f; highest of 15, median %+.2f, p=%.2f'%(np.median(md),*np.quantile(md,[.05,.95]),wilcoxon(md).pvalue,np.median(mx),wilcoxon(mx).pvalue))
hi=v>np.median(v); print('   same for the more uneven half of the plates %+.2f, the more even half %+.2f; correlation of the difference with unevenness %.2f'%(np.median(md[hi]),np.median(md[~hi]),np.corrcoef(md,np.log(v))[0,1]))
ps=lambda X:sum(x[1]>=4 and x[2]>=1 for x in X); a=[x for q in P for x in q['ref']]; b=[x for q in P for x in dis(q)]; print('   pass a lead of 4 with a match: reflected %d of %d (%.2f%%), displaced %d of %d (%.2f%%)'%(ps(a),len(a),100*ps(a)/len(a),ps(b),len(b),100*ps(b)/len(b)))
def verdict(b,nl): return ('right' if abs(b.get('minus_log',99))<=.5 else 'wrong') if b['margin']>=4 and b['nmatch']>=1 and b['peak']>=max(x[0] for x in nl) else 'inconclusive'
A=[(q,verdict(q['b'],q['ref']),verdict(q['b'],dis(q,USE)),verdict(q['b'],dis(q)),verdict(q['b'],q['ref']+dis(q))) for q in P]
for i,n in ((1,'15 reflected'),(2,'15 displaced'),(3,'30 displaced'),(4,'reflected and displaced, 45')): print('   ',n,dict(collections.Counter(x[i] for x in A)))
print('    changed with 15 displaced:',[(N[x[0]['r']],x[0]['p'],x[1],x[2],'lead %.1f peak %.1f, best reflected %.1f, displaced %.1f'%(x[0]['b']['margin'],x[0]['b']['peak'],max(y[0] for y in x[0]['ref']),max(y[0] for y in dis(x[0],USE)))) for x in A if x[1]!=x[2]])
BIN=((-9,-2),(-2,-1),(-1,-.5),(-.5,0),(0,.5)); G=[('more than 1 mag brighter',(0,1)),('0.5 to 1 mag brighter',(2,)),('within 0.5 mag',(3,4))]; pe=lambda x:.02+.75/(1+math.exp((x+.7)/.35)); T=np.zeros((len(P),5,4)); print('3. asteroids predicted at the logged time, every dated plate')
for n,q in enumerate(P):
    for k,M in q['new']['at_log'].items():
        for _,m,d in M:
            x=m-q['vl']; j=next((j for j,(a,b) in enumerate(BIN) if a<=x<b),None)
            if j is None: continue
            if k=='0': T[n,j,:3]+=(1,d<12,pe(x))
            else: T[n,j,3]+=(d<12)/6
rg=np.random.default_rng(4); right=np.array([x[1]=='right' for x in A])
def line(n,J,sel):
    Q=T[sel][:,list(J)].sum(1); s=Q.sum(0); f=lambda s:((s[1]-s[3])/s[0])/(1-s[3]/s[0]) if s[0] else np.nan; bs=[f(Q[rg.integers(0,len(Q),len(Q))].sum(0)) for _ in range(4000)]; return '%-26s %3d predicted, %3d seen, chance matches %.2f; seen after correction %.0f%% (95%% %.0f-%.0f%%), expected %.0f%%'%(n,s[0],s[1],s[3],100*f(s),*np.nanquantile(bs,[.025,.975])*100,100*s[2]/s[0])
for t,sel in(('all plates',np.ones(len(P),bool)),('reported right',right),('all others',~right)):
    print('  ',t,sel.sum()); [print('      ',line(n,J,sel)) for n,J in G]
