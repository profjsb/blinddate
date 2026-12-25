"""PROTOCOL-review6.md, checks 3 and 4, on one plate: the strictly blind run of rvcomb.py with one change to the variable stars. The curves stay in memory.
mira   undetected Miras: the outlier term counts only the share of its magnitude range that would not be detected
ecc    detached binaries (EA): the second eclipse may fall at another phase than half a cycle
usage: r6var.py OUT R plate Vlim mira|ecc"""
import os,sys; H_=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H_,H_+'/..']; import bdpaths
import types,json,numpy as np; from scipy.stats import norm
MEM={}; LOG={}
class NP(types.ModuleType):
    """numpy, except that the two files of variable-star curves are kept in memory"""
    def __getattr__(s,k): return getattr(np,k)
    def savez(s,f,**k): MEM[f]=k
    def load(s,f,*a,**k): return MEM[f] if f in MEM else np.load(f,*a,**k)
def sub(s,a,b): assert s.count(a)==1,(a,s.count(a)); return s.replace(a,b)
def unseen(v,l0):
    """share of a uniform range of 6 mag, centered on the catalog range, that a plate of limit l0 would not show"""
    m=v['max']+v['amp']/2+np.linspace(-3,3,241); f=float(norm.cdf((m-l0)/.4).mean()); LOG[v['name']]=round(f,3); return f
OFF=np.round(np.arange(.10,.901,.01),2); _B={}
def second(E,w,o):
    if (w,o) not in _B: _B[w,o]=np.array([E.dip(E.X-p-o,w) for p in E.X],'f4')
    return _B[w,o]
def eccentric(E,v,t,q,tc,f,fs,best,scatter):
    """(offset, frequency, best fit) with the second eclipse free; E is the lteb module, best its fit with half a cycle"""
    DM=E.DM; o0=.5
    def at(fr,o):
        E.DM={w:(DM[w][0],second(E,w,o)) for w in DM}
        try: return E.fitEA(((t-tc)*fr)%1,q)
        finally: E.DM=DM
    R=[at(f,o) for o in OFF]; j=int(np.argmin([r[0] for r in R])); gain=(best[0]-R[j][0])/scatter**2
    if gain>16 and abs(OFF[j]-.5)>.005: o0=float(OFF[j]); S=[at(x,o0) for x in fs]; k=int(np.argmin([r[0] for r in S])); f,best=fs[k],S[k]
    LOG[v['name']]=(o0,round(float(gain),1)); return o0,f,best
def patch(m,s,kind):
    if kind=='mira' and m=='ltpuls': s=sub(s,'l=.93*norm.cdf((L-l0)/np.hypot(sd,.4))+.07','l=.93*norm.cdf((L-l0)/np.hypot(sd,.4))+.07*V6.unseen(v,l0)')
    if kind=='ecc' and m=='lteb':
        a='f=fs[j]; _,p,w,l,d1,d2=R[j]'; s=sub(s,a,"f=fs[j]; O_=.5\n        if np.isfinite(R[j][0]): O_,f,R[j]=V6.eccentric(sys.modules[__name__] if __name__ in sys.modules else sys.modules['lteb'],v,t,q,tc,f,fs,R[j],V6.scatter(sys.modules['lteb'],q,((t-tc)*f)%1,R[j]))\n        _,p,w,l,d1,d2=R[j]"); s=sub(s,'d2*dip(XX-p-.5,w); ph=','d2*dip(XX-p-O_,w); ph=')
    return 'import r6var as V6\n'+s
def scatter(E,q,ph,b):
    _,p,w,l,d1,d2=b; r=q-(l+d1*E.dip(ph-p,w)+d2*E.dip(ph-p-.5,w)); return max(1.4826*np.median(abs(r-np.median(r))),.05)
if __name__=='__main__':
    import r6var as V6; OUT_,R_,p_,V_,K_=sys.argv[1:6]; src_=open(H_+'/rvcomb.py').read(); FNP=V6.NP('numpy'); src_=sub(src_,"sub(open(M.__file__).read(),cut,'')","V6.patch(m,sub(open(M.__file__).read(),cut,''),K_)"); src_=sub(src_,"exec(compile(s,KIND+'comb.py','exec'))","exec(compile(memory(s),KIND+'comb.py','exec'))")
    memory=lambda s:sub(s,'import ltpuls\n','import ltpuls\nnp=FNP\n').replace('os.path.exists(vf)','(vf in V6.MEM)').replace('os.path.exists(ef)','(ef in V6.MEM)')
    d_=f'{OUT_}/{os.path.basename(R_)}/lt_blind'; os.makedirs(d_,exist_ok=True)
    for c_ in('','mirror','flip','rot'):
        if os.path.exists(f'{d_}/{p_}{"_"+c_ if c_ else ""}.json'): continue
        sys.argv=['rvcomb.py',OUT_,R_,p_,V_,'lt','blind']+(['-ctl',c_] if c_ else []); exec(compile(src_,H_+'/rvcomb.py','exec'),dict(__name__='x',__file__=H_+'/rvcomb.py',V6=V6,FNP=FNP,memory=memory,K_=K_))
        if not c_: json.dump(V6.LOG,open(f'{d_}/log_{p_}.json','w'))
