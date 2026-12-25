"""PROTOCOL-review6.md, checks 2 and 5, on one plate. (a) Does a real asteroid meet its own detection after the detections are displaced? (b) The displaced searches of r4comb.py again,
with the detections of real asteroids taken out. (c) Peaks of asteroid-only searches with every control. usage: r6comb.py OUT R plate Vlim   (uses the curves linked by r4run.py in DATA/rv4)"""
import os,sys; H_=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H_,H_+'/..']; import bdpaths
import json,numpy as np; from scipy.spatial import cKDTree
OUT_,R_,p_,V_=sys.argv[1:5]; r_=os.path.basename(R_); s4_=open(H_+'/r4comb.py').read(); a_="o=dict(plate=p_,null={},at_log={})"; assert s4_.count(a_)==1; ns=dict(__name__='x',__file__=H_+'/r4comb.py'); sys.argv=['r4comb.py',bdpaths.DATA+'/rv4',R_,p_,V_]; exec(compile(s4_[:s4_.index(a_)],'r4comb.py','exec'),ns)
DROP={'xy':np.zeros((0,2))}; import builtins; builtins.R6DROP=DROP
ns['MOVE_']="\nif len(R6DROP['xy']):\n    k_=cKDTree(R6DROP['xy']).query(np.c_[X,Y])[0]>.05; X,Y=X[k_],Y[k_]\n"+ns['MOVE_']; setup,SH=ns['setup'],ns['SH_']; o=dict(plate=p_,self={},clean={},ast={})
g=setup(''); tru=g['tru']+(6.5117/24 if p_[:2]=='mf' and 10104<=int(p_[2:])<=11002 else 0); W=g['W']; S=[s for s in W if bool(s.ok(np.array([tru]))[0])] or W[:1]; tg=g['tg']; real=[]
if tg[0]<tru<tg[-2]:
    s=S[0]; k=min(int((tru-tg[0])/.125),len(tg)-2); f=(tru-tg[k])/.125; a,b=s.st[k],s.st[k+1]
    if b>a:
        x=s.x[a:b]*(1-f)+s.X[a:b]*f; y=s.y[a:b]*(1-f)+s.Y[a:b]*f; d,j=g['tr'].query(np.c_[x,y]); D=np.c_[g['X'],g['Y']]
        real=[(int(i),D[q]) for i,e,q in zip(s.i[a:b],d,j) if e<12]
o['real']=len(real); e_=np.radians(23.439); q_,d_=np.radians(g['ra0']),np.radians(g['de0']); pole=np.array([0,-np.sin(e_),np.cos(e_)]); v=np.array([pole@np.array([-np.sin(q_),np.cos(q_),0]),pole@np.array([-np.sin(d_)*np.cos(q_),-np.sin(d_)*np.sin(q_),np.cos(d_)])]); v/=np.hypot(*v)
for m in SH:      # own track against own displaced detection, over the whole window
    n=0
    for i,c in real:
        c=c+60*m*v; hit=False
        for s in W:
            u=np.where(s.i==i)[0]; A=np.c_[s.x[u],s.y[u]]; B=np.c_[s.X[u],s.Y[u]]-A; t=np.clip(((c-A)*B).sum(1)/np.maximum((B*B).sum(1),1e-9),0,1); h=np.hypot(*(A+t[:,None]*B-c).T)<12
            if h.any() and s.ok(tg[s.k[u[h]]]+t[h]*.125).any(): hit=True
        n+=hit
    o['self'][m]=n
P=lambda q:(q['peak'],q['margin'],q['nmatch']); o['ast']['real']={k:x for k,x in g['solve'](np.zeros(len(g['tf'])),False).items() if k in('peak','margin','nmatch','minus_log','best')}
for c in('mirror','flip','rot',*(f'e{m:+d}' for m in SH)): h=setup(c); o['ast'][c]=P(h['solve'](np.zeros(len(h['tf'])),False))
DROP['xy']=np.array([c for _,c in real]) if real else np.zeros((0,2))
for m in SH:
    h=setup(f'e{m:+d}'); rg=np.random.default_rng(sum(map(ord,p_+f'e{m:+d}'))); lo=int(20/h['ST']); LV,tf=h['LV'],h['tf']; roll=lambda:np.sum([np.roll(l,int(rg.integers(lo,max(lo+1,len(tf)-lo)))) for l in LV],axis=0) if len(LV) else np.zeros(len(tf)); o['clean'][m]=[P(h['solve'](roll(),False)) for _ in range(5)]
os.makedirs(f'{OUT_}/{r_}/lt_blind',exist_ok=True); json.dump(o,open(f'{OUT_}/{r_}/{p_}.json','w')); open(f'{OUT_}/{r_}/lt_blind/{p_}_rot.json','w').write('{}')      # marker for r5run.py
