"""After-the-fact checks on the scored test (not in the protocol): the same answer rule with asteroids only; expected against predicted asteroids; lead of the logged night with and without variables. usage: tbextra.py R"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,numpy as np
from scipy.stats import binomtest
R=bdpaths.root(sys.argv[1]); Q=json.load(open(R+'/fresh/sample.json')); C3=('mirror','flip','rot'); out=[]; pr=[]; ex=[]; mt=[]
K=sys.argv[2] if len(sys.argv)>2 else 'tb'; G=lambda p,c='':json.load(open(f'{R}/show/{K}_{p}{c}.json'))
lead=lambda r:r['margin'] if abs(r.get('minus_log',99))<=.5 else (r['best_that_night']-r['peak'] if r.get('best_that_night') is not None else None)
for q in Q:
    p=q['plate']; d=G(p); ctl=[G(p,'_'+c) for c in C3]; a,b=d['ast_only'],d['both']; top=max(x[0] for c in ctl for x in c['null'])
    la=a['margin']>=4 and a['nmatch']>=1 and a['peak']>=max(c['ast_only']['peak'] for c in ctl); lb=b['margin']>=4 and b['nmatch']>=1 and b['peak']>=top
    out.append(dict(p=p,nv=d['nvar'],a=lead(a),b=lead(b),la=bool(la),lb=bool(lb),aok=abs(a.get('minus_log',99))<=.5,bok=abs(b.get('minus_log',99))<=.5)); ex.append(q.get('nexp',q.get('exp',np.nan)))
    pr.append([x['npred'] for x in(b,)][0] if out[-1]['bok'] else np.nan)
la=[o for o in out if o['la']]; print('asteroids only, same rule (margin 4, one match, above 3 reflected): right',sum(o['aok'] for o in la),'wrong',sum(not o['aok'] for o in la),[ (o['p'],o['aok']) for o in la])
x=sum(o['lb'] and o['bok'] and not(o['la'] and o['aok']) for o in out); y=sum(o['la'] and o['aok'] and not(o['lb'] and o['bok']) for o in out); print('right with both but not asteroids: %d, reverse %d, McNemar p %.3f'%(x,y,binomtest(x,x+y).pvalue if x+y else 1))
print('keys in sample:',list(Q[0])); print('expected per plate mean',np.nanmean(ex) if not all(np.isnan(ex)) else 'n/a')
for lo,hi in((1,9),(10,99)):
    s=[o for o in out if lo<=o['nv']<=hi]; print('variables %d-%d: plates %d ranks first asteroids %d both %d | reported %d'%(lo,hi,len(s),sum(o['aok'] for o in s),sum(o['bok'] for o in s),sum(o['lb'] for o in s)))
json.dump(out,open(R+'/show/lead'+('' if K=='tb' else '_'+K)+'.json','w')); print('lead: ',[(o['p'],o['a'] and round(o['a'],1),o['b'] and round(o['b'],1)) for o in out])
