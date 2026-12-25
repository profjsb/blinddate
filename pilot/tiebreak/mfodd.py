import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import csv,json,numpy as np,sys
sys.argv=['x','mfl/a.json','mfl/shift_all.json','mfl']; src=open(bdpaths.code('mflist.py')).read().split("rows=[]")[0]; exec(src)
C=list(csv.DictReader(open(bdpaths.DATA+'/mfl/mf1926_corrected_times.csv'))); ix={(o['plate'],o['exposure']):i for i,o in enumerate(C)}
def show(o,f=''):
    jl,jc=Time(o['logged_mid_ut']).jd,Time(o['corrected_mid_ut']).jd; q=get_sun(Time([jl,jc],format='jd')); g=lambda j,k,s:(round(float(alt(j,q.ra.deg[k],q.dec.deg[k],s))),round(float(alt(j,float(o['ra']),float(o['dec']),s)))) if o['ra'] else None
    x=float(o['exptime_min'] or 0); print(f,o['plate'],o['exposure'],'exp',o['exptime_min'],'logged',o['logged_mid_ut'],'Bloem Sun,field',g(jl,0,BL),'| corrected',o['corrected_mid_ut'],'Areq Sun,field',g(jc,1,LA),'start LST %.4f h'%(((st(jl-x/2880)+BL[0])%360)/15),'ra %s dec %s'%(o['ra'][:7],o['dec'][:7]),'solved',o['solved'],o['evidence'],o['n_variables'],o['dlnL_shift'])
for p in('mf10734','mf10735','mf10737','mf10848'):
    i=[k for k,o in enumerate(C) if o['plate']==p]
    for k in range(min(i)-2,max(i)+3): show(C[k],'**' if k in i else '  ')
    print()
print('not whole-minute:'); [show(o,'s ') for o in C if o['evidence'].startswith('s')]
print('no position:'); [show(o) for o in C if not o['ra']]
