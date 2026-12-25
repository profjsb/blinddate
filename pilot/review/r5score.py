"""Score PROTOCOL-review5.md, checks 2 and 3, against the strictly blind runs of the same plates. usage: r5score.py fine|own"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,collections,numpy as np
M=sys.argv[1]; D=bdpaths.DATA; L=lambda f:json.load(open(f)); N={'rnd':'Test 1','tb':'Test 2','nw':'Test 3','na':'Test 4','mo':'Test 5'}; C3=('mirror','flip','rot')
old=(lambda r,p,c='':L(f'{D}/moon/mo/moon_none/{p}{c}.json' if r=='mo' else f'{D}/rv/{r}/lt_blind/{p}{c}.json')) if M=='fine' else (lambda r,p,c='':L(f'{D}/rv3/start/{r}/lt_blind/{p}{c}.json')); new=lambda r,p,c='':L(f'{D}/rv5/{M}/{r}/lt_blind/{p}{c}.json')
def verdict(f,r,p):
    try: b=f(r,p)['both']; nl=[x for c in C3 for x in f(r,p,'_'+c)['null']]
    except FileNotFoundError: return 'inconclusive',None,None
    top=max(x[0] for x in nl); ok=b['margin']>=4 and b['nmatch']>=1 and b['peak']>=top; return (('right' if abs(b.get('minus_log',99))<=.5 else 'wrong') if ok else 'inconclusive'),b,top
A=collections.Counter(); ch=[]; dm=[]; dp=[]; dt=[]; nd=0; miss=[]
for r in N:
    T=collections.Counter(); U=collections.Counter()
    for q in L(f'{D}/{r}/fresh/sample.json'):
        p=q['plate']; (a,x,tx),(b,y,ty)=verdict(old,r,p),verdict(new,r,p); T[a]+=1; U[b]+=1
        if a!=b: ch.append((N[r],p,a,b,*(z and (round(z['margin'],2),z['nmatch'],round(z['peak'],2),round(t,2),round(z.get('minus_log',99),3)) for z,t in((x,tx),(y,ty)))))
        if x and y:
            dm.append((y['margin']-x['margin'],p)); dp.append(y['peak']-x['peak']); nd+=abs(x['best']-y['best'])>.25
            if a=='right'==b: dt.append(((y['best']-x['best'])*1440,p))
        elif x or y: miss.append((p,bool(x),bool(y)))
    print(f"{N[r]}: right/wrong/inconclusive  before {T['right']}/{T['wrong']}/{T['inconclusive']}  now {U['right']}/{U['wrong']}/{U['inconclusive']}"); A.update({('before',k):v for k,v in T.items()}); A.update({('now',k):v for k,v in U.items()})
print(dict(A)); print('only one run has',miss); print('outcomes changed',len(ch),'(lead, matches, peak, best broken search, days from the log)'); [print('   ',*c) for c in ch]
g=np.array([x[0] for x in dm]); t=np.array([abs(x[0]) for x in dt]); print('plates compared',len(g),'; best night differs on',nd,'; |lead change| median %.3f, 95%% %.2f, largest %s'%(np.median(abs(g)),np.quantile(abs(g),.95),max(dm,key=lambda a:abs(a[0]))),'; peak change median %+.3f'%np.median(dp)); print('best time of plates right in both: |change| median %.2f, 95%% %.2f min, largest %s'%(np.median(t),np.quantile(t,.95),max(dt,key=lambda a:abs(a[0]))))
