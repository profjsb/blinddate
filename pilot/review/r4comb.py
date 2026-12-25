"""PROTOCOL-review4.md, checks 2 and 3, on one plate. Broken searches with the unmatched detections moved as a block perpendicular to the ecliptic, which keeps their local density and
gaps, and the asteroids predicted at the logged time whether or not the plate was dated. usage: r4comb.py OUT R plate Vlim
Uses the strictly blind variable-star curves linked by r4run.py; writes OUT/<test>/<plate>.json"""
import os,sys; H_=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H_,H_+'/..']; import bdpaths
import json; OUT_,R_,p_,V_=sys.argv[1:5]; r_=os.path.basename(R_); SH_=(5,-5,10,-10,15,-15)
src_=open(H_+'/rvcomb.py').read(); cut_="exec(compile(s,KIND+'comb.py','exec'))"; assert src_.count(cut_)==1
MOVE_='''
if CT[:1]=='e':
    e_=np.radians(23.439); q_,d_=np.radians(ra0),np.radians(de0); pole_=np.array([0,-np.sin(e_),np.cos(e_)]); E_=np.array([-np.sin(q_),np.cos(q_),0]); N_=np.array([-np.sin(d_)*np.cos(q_),-np.sin(d_)*np.sin(q_),np.cos(d_)]); v_=np.array([pole_@E_,pole_@N_]); v_/=np.hypot(*v_); X=X+60*float(CT[1:])*v_[0]; Y=Y+60*float(CT[1:])*v_[1]
'''
def setup(CTL):
    """run rvcomb.py up to its scoring, with the displacement patched into rndmatch.py, and return its variables"""
    s=src_.split(cut_)[0]; a="s=sub(s,'exec(src)','exec(PATCH(src))')"; assert s.count(a)==1
    s=s.replace(a,"pat.append(('tr=cKDTree(np.c_[X,Y]); nn=',MOVE_+'tr=cKDTree(np.c_[X,Y]); nn=')); "+a); g=dict(__name__='x',__file__=H_+'/rvcomb.py',MOVE_=MOVE_); sys.argv=['rvcomb.py',OUT_,R_,p_,V_,'lt','blind']+(['-ctl',CTL] if CTL else [])
    exec(compile(s,'rvcomb.py','exec'),g); t=g['s']; a="out=dict(plate=p,ctl=CT"; assert t.count(a)==1; exec(compile(t[:t.index(a)],'ltcomb.py','exec'),g); return g
o=dict(plate=p_,null={},at_log={}); n10=p_[:2]=='mf' and 10104<=int(p_[2:])<=11002; H6=6.5117/24
for k in(0,)+SH_:
    g=setup(f'e{k:+d}' if k else ''); np=g['np']; tru=g['tru']+(H6 if n10 else 0); W=g['W']; L=[s for s in W if bool(s.ok(np.array([tru]))[0])] or W[:1]
    o['at_log'][k]=[(m,round(float(v),2),round(float(d),1)) for m,v,d,_ in L[0].score(tru,True)[1]] if g['tg'][0]<tru<g['tg'][-1] else []
    if k:
        rg=np.random.default_rng(sum(map(ord,p_+f'e{k:+d}'))); lo=int(20/g['ST']); LV,tf=g['LV'],g['tf']; roll=lambda:np.sum([np.roll(l,int(rg.integers(lo,max(lo+1,len(tf)-lo)))) for l in LV],axis=0) if len(LV) else np.zeros(len(tf))
        o['null'][k]=[(q['peak'],q['margin'],q['nmatch']) for q in (g['solve'](roll(),False) for _ in range(5))]
    else:
        X,Y=g['X'],g['Y']; c=1200.; i=np.floor((X-X.min())/c).astype(int); j=np.floor((Y-Y.min())/c).astype(int); C=np.zeros((i.max()+1,j.max()+1)); np.add.at(C,(i,j),1); C=C[1:-1,1:-1]; o['cells']=[int(C.size),float(C.mean()),float(C.var())] if C.size else None
json.dump(o,open(f'{OUT_}/{r_}/{p_}.json','w'))
