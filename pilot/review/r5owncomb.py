"""PROTOCOL-review5.md, check 3, on one plate: the strictly blind run in the date-free windows with detections at the positions of r5own.py. The variable-star curves stay in
memory. usage: r5owncomb.py OUT R plate Vlim"""
import os,sys; H_=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H_,H_+'/..']; import bdpaths
import types,numpy as np; OUT_,R_,p_,V_=sys.argv[1:5]; f_=f'{bdpaths.DATA}/rv5/pos/{p_}.npz'; MEM={}
if not os.path.exists(f_): print(p_,'no map: counts as undated'); sys.exit()
class NP(types.ModuleType):
    """numpy, except that the two files of variable-star curves are kept in memory"""
    def __getattr__(s,k): return getattr(np,k)
    def savez(s,f,**k): MEM[f]=k
    def load(s,f,*a,**k): return MEM[f] if f in MEM else np.load(f,*a,**k)
z_=np.load(f_); POS_={(round(float(a),1),round(float(b),1)):(float(c),float(d)) for (a,b),c,d in zip(z_['px'],z_['ra'],z_['de'])}; src_=open(H_+'/rvcomb.py').read(); FNP=NP('numpy')
def sub_(s,a,b): assert s.count(a)==1,(a,s.count(a)); return s.replace(a,b)
src_=sub_(src_,"s=sub(s,'exec(src)','exec(PATCH(src))')","pat.append(('(float(x[2]),float(x[3]),','(*POS_[k],')); s=sub(s,'exec(src)','exec(PATCH(src))')"); src_=sub_(src_,"exec(compile(s,KIND+'comb.py','exec'))","exec(compile(memory(s),KIND+'comb.py','exec'))")
def memory(s): return sub_(s,'import ltpuls\n','import ltpuls\nnp=FNP\n').replace('os.path.exists(vf)','(vf in MEM)').replace('os.path.exists(ef)','(ef in MEM)')
d_=f'{OUT_}/{os.path.basename(R_)}/lt_blind'; os.makedirs(d_,exist_ok=True)
for c_ in('','mirror','flip','rot'):
    if os.path.exists(f'{d_}/{p_}{"_"+c_ if c_ else ""}.json'): continue
    sys.argv=['rvcomb.py',OUT_,R_,p_,V_,'lt','blind']+(['-ctl',c_] if c_ else []); exec(compile(src_,H_+'/rvcomb.py','exec'),dict(__name__='x',__file__=H_+'/rvcomb.py',POS_=POS_,FNP=FNP,MEM=MEM,memory=memory))
