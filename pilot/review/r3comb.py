"""One plate of PROTOCOL-review3.md: the strictly blind run of rvcomb.py, real and with its three reflections, optionally with exposures averaged.
The variable-star curves are kept only while the plate is being scored. usage: r3comb.py OUT R plate Vlim exp|same"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import r3exp
OUT_,R_,p_,V_,M_=sys.argv[1:6]; H_=os.path.dirname(os.path.abspath(__file__)); src_=open(H_+'/rvcomb.py').read(); a_="sub(open(M.__file__).read(),cut,'')"; assert src_.count(a_)==1; t_=time.time()
if M_=='exp': src_=src_.replace(a_,'r3exp.patch(m,'+a_+')')
d_=f'{OUT_}/{os.path.basename(R_)}/lt_blind'
try:
    for c_ in('','mirror','flip','rot'):
        if os.path.exists(f'{d_}/{p_}{"_"+c_ if c_ else ""}.json'): continue
        sys.argv=['rvcomb.py',OUT_,R_,p_,V_,'lt','blind']+(['-ctl',c_] if c_ else []); exec(compile(src_,H_+'/rvcomb.py','exec'),dict(__name__='x',__file__=H_+'/rvcomb.py',r3exp=r3exp))
        if r3exp.LOG and not c_: json.dump(r3exp.LOG,open(f'{d_}/log_{p_}.json','w'))
finally:
    for k_ in('ltp','lte'):
        f_=f'{d_}/{k_}_{p_}.npz'
        if os.path.isfile(f_) and not os.path.islink(f_): os.remove(f_)
print(p_,round(time.time()-t_),'s')
