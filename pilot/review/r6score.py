"""Score PROTOCOL-review6.md. usage: r6score.py controls | ablation | mira | ecc | times"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,itertools,collections,numpy as np; from scipy.stats import wilcoxon
D=bdpaths.DATA; M=sys.argv[1]; L=lambda f:json.load(open(f)); N={'rnd':'Test 1','tb':'Test 2','nw':'Test 3','na':'Test 4','mo':'Test 5'}; C3=('mirror','flip','rot'); SH=('5','-5','10','-10','15','-15'); USE=('5','-10','15')
base=lambda r,p,c='':L(f'{D}/moon/mo/moon_none/{p}{c}.json' if r=='mo' else f'{D}/rv/{r}/lt_blind/{p}{c}.json'); hit=lambda b:'right' if abs(b.get('minus_log',99))<=.5 else 'wrong'
def verdict(b,peaks): return hit(b) if b['margin']>=4 and b['nmatch']>=1 and b['peak']>=max(peaks) else 'inconclusive'
P=[(r,q['plate'],q['field']) for r in N for q in L(f'{D}/{r}/fresh/sample.json')]; ref=lambda r,p:[x[0] for c in C3 for x in base(r,p,'_'+c)['null']]; has=lambda r,p:os.path.exists(f'{D}/rv6/comb/{r}/{p}.json')
def flip(d): d=[x for x in d if x]; T=abs(sum(d)); return sum(abs(sum(s*x for s,x in zip(c,d)))>=T for c in itertools.product((1,-1),repeat=len(d)))/2**len(d) if d else 1.
if M=='controls':
    Q=[(r,p,L(f'{D}/rv6/comb/{r}/{p}.json'),L(f'{D}/rv4/{r}/{p}.json')['null']) for r,p,_ in P if has(r,p)]; n=sum(o['real'] for *_,o,_ in Q); s={k:sum(o['self'][k] for *_,o,_ in Q) for k in SH}; pl=sum(any(o['self'].values()) for *_,o,_ in Q); print('plates',len(Q),'; real asteroids detected at the logged time',n,'on',sum(o['real']>0 for *_,o,_ in Q),'plates; meet their own displaced detection:',s,'= %d of %d (%.1f%%), on %d plates'%(sum(s.values()),6*n,100*sum(s.values())/6/n,pl))
    old=lambda o,K=SH:[x[0] for k in K for x in o[k]]; d=np.array([np.median(old(c['clean']))-np.median(old(a)) for *_,c,a in Q]); m=np.array([max(old(c['clean'],USE))-max(old(a,USE)) for *_,c,a in Q]); e=np.array([np.median(old(c['clean']))-np.median(ref(r,p)) for r,p,c,_ in Q]); print('peaks, real detections removed minus kept: median of a plate, over plates median %+.3f (5%%-95%% %+.2f to %+.2f); highest of 15, median %+.2f; plates changed at all %d'%(np.median(d),*np.quantile(d,[.05,.95]),np.median(m),(abs(d)>1e-9).sum())); print('cleaned displaced minus reflected: median %+.3f, Wilcoxon p=%.2f'%(np.median(e),wilcoxon(e).pvalue))
    ps=lambda X:sum(x[1]>=4 and x[2]>=1 for x in X); a=[x for *_,o in Q for k in SH for x in o[k]]; b=[x for *_,c,_ in Q for k in SH for x in c['clean'][k]]; print('lead of 4 with a match: kept %d, removed %d of %d'%(ps(a),ps(b),len(a))); T=collections.Counter(); ch=[]
    for r,p,c,o in Q:
        b=base(r,p)['both']; v=[verdict(b,ref(r,p)),verdict(b,old(o,USE)),verdict(b,old(c['clean'],USE))]; [T.update([(n,x)]) for n,x in zip(('reflected','displaced','displaced, cleaned'),v)]
        if len(set(v))>1: ch.append((N[r],p,*v))
    print({k:v for k,v in sorted(T.items())}); print('differ:',ch)
if M=='ablation':
    for name,ctl in(('three reflections',C3),('three reflections and six displacements',C3+tuple('e%+d'%int(k) for k in SH))):
        for tests in(('nw','na','mo'),('rnd','tb','nw','na','mo')):
            T=collections.Counter(); F=collections.defaultdict(int); ch=[]; per=collections.defaultdict(collections.Counter)
            for r,p,f in P:
                if r not in tests: continue
                if not has(r,p): a=w='inconclusive'; miss=not os.path.exists(f'{D}/{r}/show/ref_{p}.npz'); assert miss or p=='rb02022',p
                else: o=L(f'{D}/rv6/comb/{r}/{p}.json')['ast']; a=verdict(o['real'],[o[c][0] for c in ctl]); w=verdict(base(r,p)['both'],ref(r,p))
                T[a,w]+=1; F[r,f]+=(w=='right')-(a=='right'); per[r][a,w]+=1
                if a!=w: ch.append((N[r],p,a,w))
            A,B=collections.Counter(),collections.Counter(); [(A.update({a:n}),B.update({w:n})) for (a,w),n in T.items()]; print(f'{name}, {len(tests)} tests: asteroids only {dict(A)}, with variables {dict(B)}; fields with a net change {sorted(x for x in F.values() if x)} of {len(F)}, sign-flip p={flip(F.values()):.4f}')
            if len(tests)==3: print('    ',{N[r]:{f'{a}>{w}':n for (a,w),n in c.items() if a!=w} for r,c in per.items()},'\n    ',ch)
if M in('mira','ecc'):
    T=collections.Counter(); ch=[]; dm=[]; dt=[]; G=[]
    for r,p,_ in P:
        f=f'{D}/rv6/{M}/{r}/lt_blind/{p}'
        if not os.path.exists(f+'_rot.json'): T['old','inconclusive']+=1; T['new','inconclusive']+=1; continue
        b,n=base(r,p)['both'],L(f+'.json')['both']; a,w=verdict(b,ref(r,p)),verdict(n,[x[0] for c in C3 for x in L(f'{f}_{c}.json')['null']]); T['old',a]+=1; T['new',w]+=1; dm.append((n['margin']-b['margin'],p)); G+=[(p,k,v) for k,v in L(f'{D}/rv6/{M}/{r}/lt_blind/log_{p}.json').items()]
        if a!=w: ch.append((N[r],p,a,w,round(b['margin'],2),round(n['margin'],2),n['nmatch']))
        if a==w=='right': dt.append(abs(n['best']-b['best'])*1440)
    g=np.array([abs(x[0]) for x in dm]); print(dict(T)); print('outcomes changed',ch); print('plates',len(dm),'; lead changed at all on',(g>1e-6).sum(),'; |change| median %.3f, 95%% %.2f, largest %s; times of right dates, largest change %.1f min'%(np.median(g),np.quantile(g,.95),max(dm,key=lambda x:abs(x[0])),max(dt)))
    if M=='ecc': o={k:v for _,k,v in G}; mv={k:v for k,v in o.items() if v[0]!=.5}; x=[(p,k) for p,k,v in G if v[0]!=.5]; print('EA stars fitted',len(o),'on',len(G),'star-plates; moved from half a cycle: %d stars, %d star-plates'%(len({k for _,k in x}),len(x)),'; offsets',sorted(v[0] for v in mv.values()))
    else: v=np.array([x[2] for x in G]); print('undetected Miras',len(v),'; share of the range unseen: median %.2f, %.2f-%.2f'%(np.median(v),v.min(),v.max()) if len(v) else '')
if M=='times':
    A=L(os.path.dirname(os.path.abspath(__file__))+'/../figures/data/asteroid_times.json'); X=[np.array([a['minutes'] for a in q['ast']]) for q in A if q['ast']]; al=np.concatenate(X); rg=np.random.default_rng(6); bs=[np.median(abs(np.concatenate([X[i] for i in rg.integers(0,len(X),len(X))]))) for _ in range(10000)]; m=np.array([abs(np.median(x)) for x in X]); m1=np.array([abs(x.mean()) for x in X]); bm=[np.median(m[rg.integers(0,len(m),len(m))]) for _ in range(10000)]
    print('readings',len(al),'plates',len(X),'; median |offset| %.1f min, 95%% %.1f-%.1f resampling plates; one value per plate (its median reading): median %.1f, 95%% %.1f-%.1f min; largest %.1f; plates with one reading %d, most %d'%(np.median(abs(al)),*np.quantile(bs,[.025,.975]),np.median(m),*np.quantile(bm,[.025,.975]),m.max(),sum(len(x)==1 for x in X),max(map(len,X))))
    k=[(i,x) for i,x in enumerate(X) if len(x)>1]; r=np.concatenate([x-x.mean() for _,x in k]); w=(r**2).sum()/(len(r)-len(k)); b=np.var([x.mean() for _,x in k],ddof=1)-w*np.mean([1/len(x) for _,x in k]); print('scatter within a plate %.1f min, between plates %.1f min'%(w**.5,max(b,0)**.5))
