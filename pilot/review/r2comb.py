"""PROTOCOL-review2.md, checks 3 and 4, on one plate and one reflection: the strictly blind run of rvcomb.py up to its asteroid scores, then
  seeds    N more sets of five broken searches with new random shifts (the shift itself is the frozen code's: every star's score curve is rolled by its own
           whole number of 10-min steps, uniform between 20 d and the window length minus 20 d, wrapping round at the ends)
  novar    the same plate without any variable star, real and broken
usage: r2comb.py OUT R plate Vlim N novar|- [-ctl mirror|flip|rot]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
OUT_,R_,p_,V_,N_,NV_=sys.argv[1:7]; C_=sys.argv[7:]; src_=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'rvcomb.py')).read(); cut_="exec(compile(s,KIND+'comb.py','exec'))"; assert src_.count(cut_)==1
sys.argv=['rvcomb.py',OUT_,R_,p_,V_,'lt','blind']+C_; exec(compile(src_.split(cut_)[0],'rvcomb.py','exec')); a_="out=dict(plate=p,ctl=CT"; assert s.count(a_)==1; exec(compile(s[:s.index(a_)],'ltcomb.py','exec'))
lo=int(20/ST); r_=dict(plate=p,ctl=CT)
def roll_(g,L): return np.sum([np.roll(l,int(g.integers(lo,max(lo+1,len(tf)-lo)))) for l in L],axis=0) if len(L) else np.zeros(len(tf))
q_=lambda r:(r['peak'],r['margin'],r['nmatch'])
base_=sum(map(ord,p+CT))
if CT:
    g_=np.random.default_rng(base_); r_['frozen']=[q_(solve(roll_(g_,LV),False)) for _ in range(5)]; r_['seeds']=[]
    for k in range(int(N_)): g_=np.random.default_rng([base_,k+1]); r_['seeds'].append([q_(solve(roll_(g_,LV),False)) for _ in range(5)])
if NV_=='novar': r_['novar']=solve(np.zeros(len(tf)),False)
json.dump(r_,open(f'{OUT_}/{os.path.basename(R_)}/r2_{p}{"_"+CT if CT else ""}.json','w'))
