"""Design-sample summary of tbcomb.py results. usage: tbsum.py R"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,os,sys,numpy as np
R=bdpaths.root(sys.argv[1]); Q=json.load(open(R+'/fresh/sample.json')); N={'a':0,'v':0,'b':0}; bad={'a':0,'v':0,'b':0}; OK=lambda d:abs(d)<=.5
lam=json.load(open(R+'/show/band.json')) if os.path.exists(R+'/show/band.json') else {}
print('plate      lam yrs nvar npred| log rank a/b |  ast margin dt | var margin dt, null var | both peak margin match dt | best of null, ctl, nullvar | var at log, sd units')
for q in Q:
    p=q['plate']; f=f'{R}/show/tb_{p}.json'
    if not os.path.exists(f): print(p,'no result'); continue
    d=json.load(open(f)); a,b,v=d['ast_only'],d['both'],d['var_only']; C=[json.load(open(f'{R}/show/tb_{p}_{c}.json')) for c in('mirror','flip','rot') if os.path.exists(f'{R}/show/tb_{p}_{c}.json')]
    nl=max([x[0] for c in C for x in c['null']]+[-99]); ct=max([c['both']['peak'] for c in C]+[-99]); nv=max(x[0] for x in d['null_var']); nvo=max(x[0] for x in d['null_var_only']); ca=max([c['ast_only']['peak'] for c in C]+[-99])
    ra=a['margin']>=5 and a['peak']-ca>=3 and a['nmatch']>=2; rv=v['margin']>=5 and v['peak']-nvo>=3; rb=b['margin']>=5 and b['peak']-max(nl,nv)>=3 and b['nmatch']>=1
    for k,r,e in(('a',ra,a),('v',rv,v),('b',rb,b)):
        dt=e.get('minus_log',99); N[k]+=r and OK(dt); bad[k]+=r and not OK(dt)
    fm=lambda e:'%+9.3f'%e.get('minus_log',99)
    print(f"{p:9s}{lam.get(p,{}).get('syn',0):5.0f}{d['years']:5.1f}{d['nvar']:4d}{len(q.get('x',[])) or a['npred']:3d} | {a.get('rank_log',-9):2d} {b.get('rank_log',-9):2d} | {a['margin']:5.1f}{fm(a)} {'R' if ra else ' '} | {v['margin']:5.1f}{fm(v)} {v['peak']:6.1f}{nvo:6.1f} {'R' if rv else ' '} | {b['peak']:6.1f}{b['margin']:6.1f} {b['nmatch']}/{b['npred']}{fm(b)} {'R' if rb else ' '} | {nl:5.1f}{ct:6.1f}{nv:6.1f} | {d.get('var_at_log',0):6.1f} frac {d.get('var_frac_better',0):.4f}")
print('right / wrong reported: asteroids',N['a'],bad['a'],' variables',N['v'],bad['v'],' both',N['b'],bad['b'])
