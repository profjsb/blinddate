"""Score the reruns of moonrun.py with the frozen answer rule. usage: moonscore.py"""
import moonlib,bdpaths,json,os,numpy as np
D=bdpaths.DATA; C3=('_mirror','_flip','_rot'); N={'rnd':'Test 1','tb':'Test 2','nw':'Test 3','na':'Test 4'}; S={r:[q['plate'] for q in json.load(open(f'{D}/{r}/fresh/sample.json'))] for r in N}; X={}
def one(r,p,l):
    f=lambda c:f'{D}/moon/{r}/moon_{l}/{p}{c}.json'
    if not os.path.exists(f('')): return None
    d=json.load(open(f(''))); b=d['both']; nl=[x for c in C3 for x in json.load(open(f(c)))['null']]; top=max(x[0] for x in nl); ok=b['margin']>=4 and b['nmatch']>=1 and b['peak']>=top; fp=sum(x[1]>=4 and x[2]>=1 and x[0]>=max(nl[j][0] for j in range(15) if j!=i) for i,x in enumerate(nl)); hit=abs(b.get('minus_log',99))<=.5; return dict(v=('right' if hit else 'wrong') if ok else 'inconclusive',first=b.get('rank_log',-9)==0,m=b['margin'],peak=b['peak'],top=top,fp=fp,d=d,n=b['nmatch'],t=b['best'])
same=0
for l in('none','0','5','10','15','20','25'):
    c={}; X[l]={}
    for r in N:
        for p in S[r]:
            o=one(r,p,l)
            if o: X[l][r,p]=o
        q=[X[l].get((r,p),{'v':'inconclusive'})['v'] for p in S[r]]; c[N[r]]='%d/%d/%d'%tuple(q.count(v) for v in('right','wrong','inconclusive'))
    A=X[l].values(); nm={'none':'no Moon','0':'REAL MOON'}.get(l,'Moon +'+l+' d'); f=[o for o in A if o['first'] and l!='none' and (o['m']>-99)]; chg=[(p,X['none'][r,p]['v'],o['v'],'%.1f>%.1f'%(X['none'][r,p]['m'],o['m'])) for (r,p),o in X[l].items() if o['v']!=X['none'][r,p]['v']]
    print(f"{nm:11s} {c} | right {sum(o['v']=='right' for o in A)} wrong {sum(o['v']=='wrong' for o in A)} | true night first {sum(o['first'] for o in A)} | broken searches passing {sum(o['fp'] for o in A)}/{15*len(A)} | changes {chg}")
b=0
for k,o in X['none'].items(): r,p=k; q=json.load(open(f'{D}/rv/{r}/lt_blind/{p}.json')); b+=q['both']['margin']==o['m'] and q['both']['best']==o['t']
print('runs without the Moon score equal to the saved ones:',b,'of',len(X['none']))
dm=lambda l:np.array([X[l][k]['m']-X['none'][k]['m'] for k in X['none'] if X['none'][k]['first'] and X[l][k]['first']]); print('mean change of the lead where the true night is first: real Moon %+.2f; moved Moon'%dm('0').mean(),' '.join('%+.2f'%dm(l).mean() for l in('5','10','15','20','25')))
print('Moon score at the true time: ',[(k[1],max(o['d']['moon_at_log'])) for k,o in X['0'].items() if o['d']['moon_at_log'] and max(o['d']['moon_at_log'])<-1])
for l in('0','5','10','15','20','25'): v=[max(o['d']['moon_at_log']) for o in X[l].values() if o['d']['moon_at_log']]; print('Moon',l,'mean score at the true time %.2f, below -1 on %d of %d'%(np.mean(v),sum(x<-1 for x in v),len(v)))
o=[(k[1],round(x['m'],1),x['v'],x['d']['moon_top'][:2],x['d']['moon_at_log']) for k,x in X['0'].items() if X['none'][k]['v']=='wrong' or x['v']=='wrong']; print('wrong date:',o)
