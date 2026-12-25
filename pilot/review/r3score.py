"""Score PROTOCOL-review3.md, checks 1 and 2, against the strictly blind runs of the same plates. usage: r3score.py exp|start"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,glob,collections,numpy as np
M=sys.argv[1]; D=bdpaths.DATA; L=lambda f:json.load(open(f)); N={'rnd':'Test 1','tb':'Test 2','nw':'Test 3','na':'Test 4','mo':'Test 5'}; C3=('mirror','flip','rot')
old=lambda r,p,c='':L(f'{D}/moon/mo/moon_none/{p}{c}.json' if r=='mo' else f'{D}/rv/{r}/lt_blind/{p}{c}.json'); new=lambda r,p,c='':L(f'{D}/rv3/{M}/{r}/lt_blind/{p}{c}.json')
def verdict(f,r,p):
    try: b=f(r,p)['both']; nl=[x for c in C3 for x in f(r,p,'_'+c)['null']]
    except FileNotFoundError: return 'inconclusive',None
    ok=b['margin']>=4 and b['nmatch']>=1 and b['peak']>=max(x[0] for x in nl); return (('right' if abs(b.get('minus_log',99))<=.5 else 'wrong') if ok else 'inconclusive'),b
A=collections.Counter(); dm=[]; dt=[]; bn=[]; night=0; ch=[]
for r in N:
    T=collections.Counter(); U=collections.Counter()
    for q in L(f'{D}/{r}/fresh/sample.json'):
        p=q['plate']; (a,x),(b,y)=verdict(old,r,p),verdict(new,r,p); T[a]+=1; U[b]+=1
        if a!=b: ch.append((N[r],p,a,b,*(z and (round(z['margin'],2),z['nmatch'],round(z.get('minus_log',99),3)) for z in(x,y))))
        if x and y:
            dm.append((y['margin']-x['margin'],p)); same=abs(x['best']-y['best'])<.25; bn.append(same)
            if a=='right'==b: dt.append(((y['best']-x['best'])*1440,p))
        elif x or y: print('   only one run has',p,bool(x),bool(y))
    print(f"{N[r]}: right/wrong/inconclusive  before {T['right']}/{T['wrong']}/{T['inconclusive']}  now {U['right']}/{U['wrong']}/{U['inconclusive']}"); A.update({('b',k):v for k,v in T.items()}); A.update({('n',k):v for k,v in U.items()})
print('all tests, before',{k[1]:v for k,v in A.items() if k[0]=='b'},'now',{k[1]:v for k,v in A.items() if k[0]=='n'}); print('outcomes changed',len(ch)); [print('   ',*c) for c in ch]
g=np.array([x[0] for x in dm]); print('plates compared',len(g),'; best night differs on',sum(not s for s in bn),'; lead changes: median |change| %.2f, 95%% %.2f, largest %s'%(np.median(abs(g)),np.quantile(abs(g),.95),max(dm,key=lambda a:abs(a[0]))))
print('best time of the plates right in both: median |change| %.2f min, largest %s'%(np.median([abs(x[0]) for x in dt]),max(dt,key=lambda a:abs(a[0]))))
if M=='exp':
    ty={v['name']:v['type'] for r in N for f in('vars','ebvars') for v in L(f'{D}/{r}/show/{f}.json')}; X=collections.defaultdict(list)
    for f in glob.glob(f'{D}/rv3/exp/*/lt_blind/log_*.json'):
        for n,v in L(f).items(): X[ty[n]].append(v)
    print('largest change of a predicted magnitude over the cycle, by type: number of star-plates, median, 90%, largest'); [print('    %-5s %4d  %.3f  %.3f  %.3f'%(k,len(v),np.median(v),np.quantile(v,.9),max(v))) for k,v in sorted(X.items())]
