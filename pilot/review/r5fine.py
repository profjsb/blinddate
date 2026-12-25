"""PROTOCOL-review5.md, check 2, on one plate: the strictly blind run of rvcomb.py with trial times 2.5 min apart instead of 10. The random shifts of the broken searches are the
same ones (four fine steps for each coarse step). The variable-star curves stay in memory. usage: r5fine.py OUT R plate Vlim"""
import os,sys; H_=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H_,H_+'/..']; import bdpaths
import types,numpy as np; OUT_,R_,p_,V_=sys.argv[1:5]; MEM={}
class NP(types.ModuleType):
    """numpy, except that the two files of variable-star curves are kept in memory"""
    def __getattr__(s,k): return getattr(np,k)
    def savez(s,f,**k): MEM[f]=k
    def load(s,f,*a,**k): return MEM[f] if f in MEM else np.load(f,*a,**k)
FNP=NP('numpy'); src_=open(H_+'/rvcomb.py').read(); cut_="exec(compile(s,KIND+'comb.py','exec'))"; assert src_.count(cut_)==1
def sub_(s,a,b,n=1): assert s.count(a)==n,(a,s.count(a)); return s.replace(a,b)
def fine(s):
    s=sub_(s,'ST=10/1440.;','ST=2.5/1440.;'); s=sub_(s,'import ltpuls\n','import ltpuls\nnp=FNP\n'); s=s.replace('os.path.exists(vf)','(vf in MEM)').replace('os.path.exists(ef)','(ef in MEM)')
    s=sub_(s,"lo=int(20/ST)\n","lo=int(20/ST); LO_=int(20/(10/1440.)); N10_=len(np.arange(tg[0]+10/1440.,tg[-1]-10/1440.,10/1440.))\n"); return sub_(s,'int(rg.integers(lo,max(lo+1,len(tf)-lo)))','4*int(rg.integers(LO_,max(LO_+1,N10_-LO_)))')
d_=f'{OUT_}/{os.path.basename(R_)}/lt_blind'; os.makedirs(d_,exist_ok=True)
for c_ in('','mirror','flip','rot'):
    if os.path.exists(f'{d_}/{p_}{"_"+c_ if c_ else ""}.json'): continue
    sys.argv=['rvcomb.py',OUT_,R_,p_,V_,'lt','blind']+(['-ctl',c_] if c_ else []); g=dict(__name__='x',__file__=H_+'/rvcomb.py',FNP=FNP,MEM=MEM,fine=fine); exec(compile(src_.replace(cut_,"exec(compile(fine(s),KIND+'comb.py','exec'))"),H_+'/rvcomb.py','exec'),g)
