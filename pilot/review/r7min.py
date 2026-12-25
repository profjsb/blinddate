"""PROTOCOL-review7.md, checks 1 and 2, on one plate: the real and the broken searches scored at every minute. usage: r7min.py OUT R plate Vlim [-own]
-own: the chain of the fifth and sixth reviews (positions of r5own.py), for the demonstration plates. The variable-star curves are linked by r4run.py in DATA/rv4, or kept in memory."""
import os,sys; H_=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H_,H_+'/..']; import bdpaths
import json,types,numpy as np; OWN='-own' in sys.argv; OUT_,R_,p_,V_=[a for a in sys.argv[1:] if a!='-own'][:4]; r_=os.path.basename(R_); MEM={}
class NP(types.ModuleType):
    def __getattr__(s,k): return getattr(np,k)
    def savez(s,f,**k): MEM[f]=k
    def load(s,f,*a,**k): return MEM[f] if f in MEM else np.load(f,*a,**k)
FNP=NP('numpy'); src_=open(H_+'/rvcomb.py').read(); cut_="exec(compile(s,KIND+'comb.py','exec'))"; assert src_.count(cut_)==1
def sub(s,a,b): assert s.count(a)==1,(a,s.count(a)); return s.replace(a,b)
def setup(c):
    """ltcomb.py up to its scoring; returns its variables"""
    s=src_.split(cut_)[0]; g=dict(__name__='x',__file__=H_+'/rvcomb.py')
    if OWN: z=np.load(f'{bdpaths.DATA}/rv5/pos/{p_}.npz'); g['POS_']={(round(float(a),1),round(float(b),1)):(float(x),float(y)) for (a,b),x,y in zip(z['px'],z['ra'],z['de'])}; s=sub(s,"s=sub(s,'exec(src)','exec(PATCH(src))')","pat.append(('(float(x[2]),float(x[3]),','(*POS_[k],')); s=sub(s,'exec(src)','exec(PATCH(src))')")
    sys.argv=['rvcomb.py',bdpaths.DATA+'/rv4' if not OWN else OUT_,R_,p_,V_,'lt','blind']+(['-ctl',c] if c else []); exec(compile(s,'rvcomb.py','exec'),g); t=g['s']; k="out=dict(plate=p,ctl=CT"; t=t[:t.index(k)]
    if OWN: g.update(FNP=FNP,MEM=MEM); t=sub(t,'import ltpuls\n','import ltpuls\nnp=FNP\n').replace('os.path.exists(vf)','(vf in MEM)').replace('os.path.exists(ef)','(ef in MEM)')
    exec(compile(t,'ltcomb.py','exec'),g); return g
def minutes(g):
    """times (every minute, night limits at one site at least) and the best asteroid score over the sites"""
    tf=g['tf']; T,A,N=[],[],[]; a=tf[0]
    while a<tf[-1]:
        t=np.arange(a,min(a+400.,tf[-1]),1/1440.); a=t[-1]+1/1440.; g['tf']=t; S=np.array([g['agrid'](s) for s in g['W']]); k=np.isfinite(S).any(0); S=np.where(np.isfinite(S),S,-1e9)[:,k]; T.append(t[k]); A.append(S.max(0)); N.append(S.argmax(0))
    g['tf']=tf; return np.concatenate(T),np.concatenate(A),np.concatenate(N)
def best(T,X,n=None,g=None):
    j=int(np.argmax(X)); far=abs(T-T[j])>.25; return j,float(X[j]),float(X[j]-X[far].max()) if far.any() else 99.
o=dict(plate=p_,null=[]); g=setup(''); T,A,N=minutes(g); X=A+np.interp(T,g['tf'],g['VL']); j,pk,mg=best(T,X); F=g['W'][N[j]].score(T[j],True)[1]; tru=g['tru']; o.update(peak=pk,margin=mg,best=float(T[j]),nmatch=sum(f[2]<12 for f in F),minus_log=float(T[j]-tru) if g['inw'] else 99.,site=int(N[j]))
d=abs(T-T[j]); riv=(d>1/24)&(d<=.25); near=d<=.25; o['inside']=float(pk-X[riv].max()) if riv.any() else 99.; o['rival_h']=float((T[riv][int(np.argmax(X[riv]))]-T[j])*24) if riv.any() else None
w=np.exp(X[near]-pk); w/=w.sum(); q=np.argsort(-w); k=q[:np.searchsorted(np.cumsum(w[q]),.95)+1]; t=T[near][k]; off=6.5117/24 if p_[:2]=='mf' and 10104<=int(p_[2:])<=11002 else 0.; o.update(set_min=len(k),span_min=float((t.max()-t.min())*1440)+1,log_in=bool(abs(t-tru-off).min()<=1/1440.),gap_min=float(abs(t-tru-off).min()*1440))
for c in('mirror','flip','rot'):
    h=setup(c); T,A,N=minutes(h); tf,LV,ST=h['tf'],h['LV'],h['ST']; rg=np.random.default_rng(sum(map(ord,p_+c))); lo=int(20/ST)
    for _ in range(5): VV=np.sum([np.roll(l,int(rg.integers(lo,max(lo+1,len(tf)-lo)))) for l in LV],axis=0) if len(LV) else np.zeros(len(tf)); o['null'].append(best(T,A+np.interp(T,tf,VV))[1])
os.makedirs(f'{OUT_}/{r_}/lt_blind',exist_ok=True); json.dump(o,open(f'{OUT_}/{r_}/{p_}.json','w')); open(f'{OUT_}/{r_}/lt_blind/{p_}_rot.json','w').write('{}')      # marker for r5run.py
