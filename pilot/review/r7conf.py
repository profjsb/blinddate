"""PROTOCOL-review7.md, check 4: Test 3 with exactly the configuration locked for Test 2 (tbcomb.py: asteroids and pulsating stars, no eclipsing binaries, no saturation cut), strictly
blind, and Test 2 the same way. usage: r7conf.py [workers]   writes DATA/rv7/conf"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H+'/..'); import bdpaths
import json,subprocess,collections; from concurrent.futures import ThreadPoolExecutor; from scipy.stats import beta
D=bdpaths.DATA; O=D+'/rv7/conf'; L=lambda f:json.load(open(f)); R={}
def go(a):
    r,p,v=a
    for c in('','mirror','flip','rot'):
        if not os.path.exists(f'{O}/{r}/tb_blind/{p}{"_"+c if c else ""}.json'): q=subprocess.run([sys.executable,'-W','ignore',H+'/rvcomb.py',O,r,p,v,'tb','blind']+(['-ctl',c] if c else []),capture_output=True,text=True); assert not q.returncode,q.stderr[-400:]
    for k in('tbv',):
        f=f'{O}/{r}/tb_blind/{k}_{p}.npz'
        if os.path.exists(f): os.remove(f)
J=[(r,p,'%.3f'%w['vl']) for r in('tb','nw') for p,w in L(f'{D}/{r}/show/win.json').items() if os.path.exists(f'{D}/{r}/show/ref_{p}.npz')]
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 5) as ex: list(ex.map(go,J))
F=collections.defaultdict(set)
for r in('tb','nw'):
    T=collections.Counter(); X=[]
    for q in L(f'{D}/{r}/fresh/sample.json'):
        p=q['plate']; f=f'{O}/{r}/tb_blind/{p}'
        if not os.path.exists(f+'.json'): T['inconclusive']+=1; continue
        b=L(f+'.json')['both']; n=[x[0] for c in('mirror','flip','rot') for x in L(f'{f}_{c}.json')['null']]; v=('right' if abs(b.get('minus_log',99))<=.5 else 'wrong') if b['margin']>=4 and b['nmatch']>=1 and b['peak']>=max(n) else 'inconclusive'; T[v]+=1
        if v!='inconclusive': F[r].add(q['field']); X.append(p)
    R[r]=T; print({'tb':'Test 2','nw':'Test 3'}[r],dict(T),'reports in',len(F[r]),'fields',X)
k=sum(R[r]['right'] for r in R); w=sum(R[r]['wrong'] for r in R); n=60; m=len(F['tb'])+len(F['nw']); print('pooled: %d right (%.0f%%, 95%% %.0f-%.0f%%), %d wrong; no wrong date in %d reports: limit %.0f%%, in %d fields: %.0f%%'%(k,100*k/n,100*beta.ppf(.025,k,n-k+1),100*beta.ppf(.975,k+1,n-k),w,k+w,100*(1-.025**(1/(k+w))),m,100*(1-.025**(1/m))))
