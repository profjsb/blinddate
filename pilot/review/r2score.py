"""Score the runs of r2run.py (PROTOCOL-review2.md, checks 3 and 4), and check the detection chance p_i of Equation (2). usage: r2score.py"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,math,collections,numpy as np
D=bdpaths.DATA; L=lambda f:json.load(open(f)); N={'rnd':'Test 1','tb':'Test 2','nw':'Test 3','na':'Test 4','mo':'Test 5'}; C3=('mirror','flip','rot'); same=tot=0; V={}; NV={}; K=20
main=lambda r,p:L(f'{D}/moon/mo/moon_none/{p}.json' if r=='mo' else f'{D}/rv/{r}/lt_blind/{p}.json'); hit=lambda b:abs(b.get('minus_log',99))<=.5
def verdict(b,nl): return ('right' if hit(b) else 'wrong') if b['margin']>=4 and b['nmatch']>=1 and b['peak']>=max(x[0] for x in nl) else 'inconclusive'
for r in N:
    for q in L(f'{D}/{r}/fresh/sample.json'):
        p=q['plate']; f=[f'{D}/rv2/{r}/r2_{p}_{c}.json' for c in C3]
        if not all(map(os.path.exists,f)): continue
        R=[L(x) for x in f]; b=main(r,p)['both']; o=[x for c in C3 for x in L(f'{D}/moon/mo/moon_none/{p}_{c}.json' if r=='mo' else f'{D}/rv/{r}/lt_blind/{p}_{c}.json')['null']]; z=[x for d in R for x in d['frozen']]; tot+=1; same+=all(abs(x[0]-y[0])<1e-9 for x,y in zip(o,z)); V[r,p]=[verdict(b,z)]+[verdict(b,[x for d in R for x in d['seeds'][k]]) for k in range(K)]
        g=f'{D}/rv2/{r}/r2_{p}.json'
        if os.path.exists(g): a=L(g)['novar']; NV[r,p]=(V[r,p][0],verdict(a,[(d['novar']['peak'],) for d in R]),b['margin'],a['margin'],a.get('minus_log'))
print('plates',tot,'; saved broken searches reproduced on',same); ch={k:sum(x!=v[0] for x in v[1:]) for k,v in V.items()}; print('new random draws: %d of %d repeats change an outcome (%.1f%%), on %d plates:'%(sum(ch.values()),K*len(V),100*sum(ch.values())/K/len(V),sum(c>0 for c in ch.values())),[(k[1],V[k][0],f'{c}/{K}',main(*k)['both']['margin'].__round__(1)) for k,c in ch.items() if c])
for r in N: v=[x for k,x in V.items() if k[0]==r]; q=np.array([[sum(x[i]==s for x in v) for i in range(K+1)] for s in('right','wrong')]); print(f'   {N[r]}: right {q[0,0]} as reported, {q[0,1:].min()}-{q[0,1:].max()} (mean {q[0,1:].mean():.1f}) with new draws; wrong {q[1,0]}, {q[1,1:].min()}-{q[1,1:].max()}')
print('no filter answer:',len(NV),'plates; with variables taken as blue -> without variables'); print('   ',collections.Counter(v[:2] for v in NV.values())); print('   ',[(N[k[0]],k[1],v) for k,v in NV.items() if v[0]!=v[1]]); print('    lead of the true night with and without:',[(k[1],round(v[2],1),round(v[3],1)) for k,v in NV.items() if v[0]=='right' or v[1]=='right'])
B={k:[0,0,0.] for k in((-9,-2),(-2,-1),(-1,-.5),(-.5,0),(0,.5))}
for r in N:
    W=L(f'{D}/{r}/show/win.json')
    for (r_,p),v in V.items():
        if r_!=r or v[0]!='right': continue
        for n,m,d,l in main(r,p)['both']['matches']:
            x=m-W[p]['vl']
            for k in B:
                if k[0]<=x<k[1]: B[k][0]+=1; B[k][1]+=d<12; B[k][2]+=.02+.75/(1+math.exp((x+.7)/.35))
print('asteroids predicted on plates dated correctly: V minus V_lim, number, seen within 12 arcsec, expected by p_i'); [print('   ',k,v[0],v[1],'%.1f'%v[2],'(%.0f%% seen, %.0f%% expected)'%(100*v[1]/v[0],100*v[2]/v[0])) for k,v in B.items() if v[0]]
