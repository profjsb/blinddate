"""Score the tie-breaker test exactly as PROTOCOL-tiebreak.md says. usage: tbscore.py R [tb|pt]
Answer rule: >=1 asteroid matched, margin >=4 over any date >0.25 d away, score >= best of the 15 broken searches. Right = within 0.5 d of the log.
Old rule (asteroids only): margin >=5, 3 above the best reflected search, >=2 matches."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,os,sys,numpy as np
from scipy.stats import beta,binomtest
R=bdpaths.root(sys.argv[1]); K=sys.argv[2] if len(sys.argv)>2 else 'tb'; Q=json.load(open(R+'/fresh/sample.json')); G=lambda p,c='':json.load(open(f'{R}/show/{K}_{p}{c}.json')); C3=('mirror','flip','rot')
def cp(k,n): return (0. if k==0 else beta.ppf(.025,k,n-k+1),1. if k==n else beta.ppf(.975,k+1,n-k)) if n else (0,1)
T={'both':[0,0],'ast':[0,0],'var':[0,0]}; rk=[]; rows=[]; nb=fb=0; miss=[]
print('plate      yrs nvar npred | rank of logged night: ast both | BOTH peak margin match minus-log(d) | best broken | verdict | ast-only | var-only')
for q in Q:
    p=q['plate']
    if not os.path.exists(f'{R}/show/{K}_{p}.json') or not all(os.path.exists(f'{R}/show/{K}_{p}_{c}.json') for c in C3): miss.append(p); rk.append((0,0)); continue
    d=G(p); ctl=[G(p,'_'+c) for c in C3]; a,b,v=d['ast_only'],d['both'],d['var_only']; nl=[x for c in ctl for x in c['null']]; assert len(nl)==15,(p,len(nl)); top=max(x[0] for x in nl)
    ca=max(c['ast_only']['peak'] for c in ctl); nvo=max(x[0] for x in d['null_var_only'])
    rb=b['margin']>=4 and b['nmatch']>=1 and b['peak']>=top; ra=a['margin']>=5 and a['nmatch']>=2 and a['peak']-ca>=3; rv=v['margin']>=5 and v['peak']-nvo>=3
    ver={}
    for k,r,e in(('both',rb,b),('ast',ra,a),('var',rv,v)):
        ok=abs(e.get('minus_log',99))<=.5; ver[k]='-' if not r else 'RIGHT' if ok else 'WRONG'
        if r: T[k][0 if ok else 1]+=1
    nb+=15; fb+=sum(x[1]>=4 and x[2]>=1 and x[0]>=max(nl[j][0] for j in range(15) if j!=i) for i,x in enumerate(nl))
    rk.append((a.get('rank_log',-9)==0,b.get('rank_log',-9)==0)); rows.append((p,d['nvar'],b['npred'],ver['both'],b.get('minus_log',99),b['margin'],b['nmatch']))
    print(f"{p:9s}{d['years']:5.1f}{d['nvar']:4d}{a['npred']:5d} | {a.get('rank_log',-9):4d}{b.get('rank_log',-9):4d} | {b['peak']:6.1f}{b['margin']:6.1f} {b['nmatch']}/{b['npred']} {b.get('minus_log',99):+10.3f} | {top:6.1f} | {ver['both']:5s} | {ver['ast']:5s} {a['margin']:5.1f}{a.get('minus_log',99):+10.3f} | {ver['var']:5s}{v.get('minus_log',99):+10.3f}")
n=len(Q); print('\nno result (count as no answer):',miss)
for k,l in(('both','asteroids + variables, frozen rule'),('ast','asteroids only, old rule'),('var','variables only')):
    r,w=T[k]; print('%-36s right %d/%d = %.0f%% (%.0f-%.0f)  wrong %d of %d reported (%.0f-%.0f%%)  no answer %d'%(l,r,n,100*r/n,*(100*x for x in cp(r,n)),w,r+w,*(100*x for x in cp(w,r+w)),n-r-w))
A=np.array(rk); x,y=int((A[:,1]&~A[:,0]).sum()),int((A[:,0]&~A[:,1]).sum()); print('logged night ranks first: asteroids alone %d, both %d; gained %d lost %d; exact McNemar p = %.4f'%(A[:,0].sum(),A[:,1].sum(),x,y,binomtest(x,x+y).pvalue if x+y else 1))
print('broken searches passing %d of %d = %.1f%%'%(fb,nb,100*fb/max(nb,1)))
print('minutes from log, right answers:',sorted(round(1440*r[4],1) for r in rows if r[3]=='RIGHT'))
for lo,hi in((0,0),(1,4),(5,9),(10,99)):
    s=[r for r in rows if lo<=r[1]<=hi]; print('  variables %d-%d: %d plates, right %d wrong %d'%(lo,hi,len(s),sum(r[3]=='RIGHT' for r in s),sum(r[3]=='WRONG' for r in s)))
json.dump(dict(T=T,rows=rows,rank=[list(map(bool,z)) for z in rk],broken=[int(fb),nb],missing=miss),open(f'{R}/show/score_{K}.json','w'))
