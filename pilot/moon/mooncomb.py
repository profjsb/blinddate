"""rvcomb.py's strictly blind rerun with the Moon score added, for several positions of the Moon in one pass.
usage: mooncomb.py OUT R plate Vlim LAGS [-ctl mirror|flip|rot]   (LAGS: sidereal days the Moon is moved, comma-separated; 0 = the real Moon, none = no Moon score, which must reproduce the saved result)"""
import moonlib as L,bdpaths,sys,os,json,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); OUT,R,p,Vl,LAGS=sys.argv[1:6]; CTL=sys.argv[6:]; SC=json.load(open(H+'/moonscore.json')); _q=next(q for q in json.load(open(bdpaths.root(R)+'/fresh/sample.json')) if q['plate']==p); _u=np.array([np.interp(np.clip(_q['lim'],13,17),SC['lim'],r) for r in SC['u']])
def moon(t,ra,de,site,lag):
    if lag=='none': return np.zeros(len(t))
    return np.maximum(np.interp(L.state(np.asarray(t)+float(lag)*.99726957,ra,de,site)['dV'],SC['dV'],_u),SC['floor'])
src=open(os.path.join(H,'..','review','rvcomb.py')).read()
def one(s,a,b):
    assert s.count(a)==1,(s.count(a),a); return s.replace(a,b)
src=one(src,"def PATCH(t):","""s=sub(s,"+np.interp(tt,tf,VV); q=","+np.interp(tt,tf,VV)+np.interp(tt,tf,MS[n]); q=")
s=sub(s,"ast_eb=solve(VE) if not CT else None,ast_pul=solve(VP) if not CT else None","ast_eb=None,ast_pul=None"); s=sub(s,"for _ in range(15)","for _ in range(0)"); s=sub(s,"for r in (solve(broken(),False) for _ in range(5))]        # real","for r in ()]        # real")
def PATCH(t):""")
cut_="exec(compile(s,KIND+'comb.py','exec'))"; pre_,_=src.split(cut_); a_="ANY=np.isfinite(AG).any(0)"; out_=f'{OUT}/{os.path.basename(R)}'; lags_=LAGS.split(',')
sys.argv=['rvcomb.py',OUT,R,p,Vl,'lt','blind']+CTL; exec(compile(pre_,'rvcomb.py','exec')); assert s.count(a_)==1; s_=s; i_=s_.index(a_); j_=s_.index("print(p,CT or 'real'"); exec(compile(s_[:i_],'ltcomb.py','exec')); ag_=AG.copy()      # the run up to the asteroid scores, once; the names ending in _ are safe from the code being run
for lag_ in lags_:
    MS=np.array([moon(tf,ra0,de0,q,lag_) for q in SITES]); AG=ag_+MS; o_=f'{out_}/moon_{lag_}'; os.makedirs(o_,exist_ok=True); exec(compile(s_[i_:j_].replace("open(f'"+OUTD+"/{p}","open(f'"+o_+"/{p}"),'ltcomb.py','exec'))
    f_=f'{o_}/{p}{"_"+CT if CT else ""}.json'; d_=json.load(open(f_)); d_['moon_top']=[round(float(np.interp(q[1],tf,MS[q[2]])),2) for q in d_['both']['top']]; g_=[bool(w.ok(np.array([tru]))[0]) for w in W]; d_['moon_at_log']=[round(float(np.interp(tru,tf,m)),2) for m,k in zip(MS,g_) if k] if inw else []; json.dump(d_,open(f_,'w'))
