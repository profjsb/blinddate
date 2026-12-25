"""PROTOCOL-review7.md, checks 3, 5, 6, 7 and 8, from results on disk. usage: r7stats.py night | epochs | ablation | moon | stars"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..',H+'/../moon']; import bdpaths
import json,glob,csv,itertools,collections,numpy as np
D=bdpaths.DATA; M=sys.argv[1]; L=lambda f:json.load(open(f)); N={'rnd':'Test 1','tb':'Test 2','nw':'Test 3','na':'Test 4','mo':'Test 5'}; C3=('mirror','flip','rot'); SH=('5','-5','10','-10','15','-15')
base=lambda r,p,c='':L(f'{D}/moon/mo/moon_none/{p}{c}.json' if r=='mo' else f'{D}/rv/{r}/lt_blind/{p}{c}.json'); hit=lambda b:'right' if abs(b.get('minus_log',99))<=.5 else 'wrong'; P=[(r,q['plate'],q['field']) for r in N for q in L(f'{D}/{r}/fresh/sample.json')]
def verdict(b,peaks): return hit(b) if b['margin']>=4 and b['nmatch']>=1 and (not peaks or b['peak']>=max(peaks)) else 'inconclusive'
def flip(d): d=[x for x in d if x]; T=abs(sum(d)); return sum(abs(sum(s*x for s,x in zip(c,d)))>=T for c in itertools.product((1,-1),repeat=len(d)))/2**len(d) if d else 1.
if M=='night':
    X=[]
    for r,p,_ in P:
        try: b=base(r,p)['both']; n=[x[0] for c in C3 for x in base(r,p,'_'+c)['null']]
        except FileNotFoundError: continue
        if verdict(b,n)=='right': t=b['minus_log']*1440; X.append((abs(t-(390.7 if p[:2]=='mf' and 10104<=int(p[2:])<=11002 else 0)),p,round(t,1)))
    x=np.array([a[0] for a in X]); print('right dates',len(x),'; within',{m:int((x<=m).sum()) for m in(5,10,20,30,60)},'min of the log (1926 run: of the corrected log); median %.1f, largest'%np.median(x),sorted(X)[-4:],'; plates of the 1926 run',[a for a in X if a[1][:2]=='mf' and 10104<=int(a[1][2:])<=11002])
if M=='epochs':
    R=L(D+'/rv3/epochs.json')
    for n,g in(('M44 (Barron et al.)',('barron',)),('held out, 48',('held-out 48',)),('held out, 32',('held-out 32',)),('held out, all 80',('held-out 48','held-out 32')),('Tests 1-5',tuple(N))):
        for k in('old','new'):
            q=[o for o in R.values() if o['group'] in g and o[k]]; e=np.array([abs(o[k]['t']-o['logged']) for o in q]); s=np.array([o[k]['sig'] for o in q]); print('%-20s %-10s %3d dated: median |error| %.2f yr, rms %.2f; within 1, 2, 3 yr %d, %d, %d; within 1, 2, 3 sigma %.0f, %.0f, %.0f%%'%(n,{'old':'DASCH map','new':'date-free'}[k],len(q),np.median(e),np.sqrt((e**2).mean()),*[(e<y).sum() for y in(1,2,3)],*[100*(e<y*s).mean() for y in(1,2,3)]))
if M=='ablation':
    Q=[(r,p,f) for r,p,f in P if r in('nw','na','mo')]; al={p:L(f'{D}/rv6/comb/{r}/{p}.json')['ast'] for r,p,_ in Q if os.path.exists(f'{D}/rv6/comb/{r}/{p}.json')}; CT=C3+tuple('e%+d'%int(k) for k in SH)
    def arm(r,p,k):
        """outcomes (asteroids only, with variables) with nine controls on both sides, draw k; k=None: no controls"""
        if p not in al: return 'inconclusive','inconclusive'
        b=base(r,p)['both']; a=al[p]
        if k is None: return verdict(a['real'],[]),verdict(b,[])
        nl=L(f'{D}/rv4/{r}/{p}.json')['null']; return verdict(a['real'],[a[c][0] for c in CT]),verdict(b,[base(r,p,'_'+c)['null'][k][0] for c in C3]+[nl[s][k][0] for s in SH])
    for k in(0,1,2,3,4,None):
        T=collections.Counter(); F=collections.defaultdict(int); per=collections.defaultdict(collections.Counter)
        for r,p,f in Q: a,w=arm(r,p,k); T[a,w]+=1; F[r,f]+=(w=='right')-(a=='right'); per[N[r]][a,w]+=1
        A,B=collections.Counter(),collections.Counter(); [(A.update({a:n}),B.update({w:n})) for (a,w),n in T.items()]; f=lambda c:'%d/%d/%d'%(c['right'],c['wrong'],c['inconclusive']); print('no controls' if k is None else f'nine controls each, draw {k+1}',': asteroids only',f(A),', with variables',f(B),'; gained',sum(n for (a,w),n in T.items() if w=='right'!=a),'lost',sum(n for (a,w),n in T.items() if a=='right'!=w),'; fields up %d, down %d of %d, sign-flip p=%.3f'%(sum(x>0 for x in F.values()),sum(x<0 for x in F.values()),len(F),flip(F.values())),'' if k else {t:{f'{a}>{w}':n for (a,w),n in c.items() if a!=w} for t,c in per.items()})
if M=='moon':
    s=open(H+'/../moon/habits.py').read().split('\n'); i=next(k for k,l in enumerate(s) if l.startswith('np.savez')); exec('\n'.join(s[:i]))      # exposures, sites, and the same field on the 28 other nights
    use=keep&(sca<=450)&(lim>=13); nd=np.round(jd-.5*0+lo/360).astype(int); have=collections.defaultdict(set); [have[a].add(b) for a,b in zip(ser,np.floor(jd+lo/360).astype(int))]; night=np.floor(jd[:,None]+k*.99726957+lo[:,None]/360).astype(int); on=np.array([[b in have[a] for b in row] for a,row in zip(ser,night)])
    def ratio(ok,q,name):
        w=ok[q].astype(float); w/=w.sum(1)[:,None]; m=(C['ill'][q]>.9)&(C['sep'][q]<30)&(C['malt'][q]>0); ex=(w*m).sum(); ob=m[:,14].sum(); rg=np.random.default_rng(7); print('%-58s %5d exposures, %.1f nights each: logged %d, expected %.0f, ratio %.3f'%(name,q.sum(),ok[q].sum(1).mean(),ob,ex,ob/ex))
    g=C['alt']>20; ratio(good,use,'as published: night limits'); a=g&(C['sun']<-18); ratio(a,use&a[:,14],'(a) Sun below -18 deg on every night'); b=good&on; ratio(b,use&(b.sum(1)>1),'(b) nights with a logged exposure of the same series'); c=a&on; ratio(c,use&a[:,14]&(c.sum(1)>1),'both')
if M=='stars':
    n=0; X=[]
    for f in glob.glob(D+'/eb/lc/*.json')[:400]+glob.glob(D+'/tb/show/lc/*.json')[:100]:
        r=[x for x in csv.DictReader(L(f)) if x['date_jd'] and x['ra_cat_corrected'] and x['pm_dec_masyr'] and x['dec_cat_corrected']]
        if len(r)<100 or abs(float(r[0]['pm_dec_masyr']))<10: continue
        t=np.array([float(x['date_jd']) for x in r])/365.25; y=np.array([float(x['dec_cat_corrected']) for x in r])*3.6e6; X.append((np.polyfit(t-t.mean(),y,1)[0],float(r[0]['pm_dec_masyr'])))
    X=np.array(X); print('stars with |pm_dec| over 10 mas/yr:',len(X),'; motion of the catalog position in declination with the logged date, over the catalog proper motion: median %.3f, 5%%-95%% %.3f-%.3f'%(np.median(X[:,0]/X[:,1]),*np.quantile(X[:,0]/X[:,1],[.05,.95])))
    lim={p:L(f'{D}/{r}/fresh/sample.json') for r,p,_ in P[:0]}; LM={q['plate']:q['lim'] for r in N for q in L(f'{D}/{r}/fresh/sample.json')}; pm=[]
    for f in glob.glob(D+'/rv5/stars/*.csv'):
        p=os.path.basename(f).rsplit('_',1)[0]
        if p in LM: t=np.array([[float(v) for v in l.split(',')] for l in open(f).read().split('\n')[1:] if l]).reshape(-1,6); t=t[t[:,5]<LM[p]]; pm.append(np.hypot(t[:,3],t[:,4]))
    pm=np.concatenate(pm)/1000; print('catalog stars the plates can show, in the patches:',len(pm),'; proper motion over 0.1 arcsec/yr %.2f%%, over 0.3 %.3f%%; median %.4f'%(100*(pm>.1).mean(),100*(pm>.3).mean(),np.median(pm)))
