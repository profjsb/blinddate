"""mf10594: 19 eclipsing binaries cannot choose between the logged time and +6.51 h. Is the date wrong? Score every 10 min within 40 d of the log, against mf10584 (same night-run, known good shift) as a control."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,numpy as np
S=bdpaths.DATA; import ebclock as eb, varclock2 as vc
from concurrent.futures import ProcessPoolExecutor
H=np.arange(-40*24,40*24,1/6.); T0=2424733.; D=json.load(open(S+'/mfl/a.json'))
def one(a):
    v,ps=a; r=[x for x in eb.curve(v['name']) if x['magcal_magdep'] and x['series'] not in vc.NONBLUE]; t,m,e,dt=(vc.arr(r,c) for c in('date_jd','magcal_magdep','magcal_local_rms','time_accuracy_days')); se=np.array([x['series'] for x in r]); no=np.array([int(x['plate_number']) for x in r]); y=2000+(t-2451545)/365.25
    ok=np.isfinite(m)&(np.nan_to_num(e,nan=.5)<.4)&(np.nan_to_num(dt,nan=1)<=.02)&(m>v['max']-1.5)&(m<v['max']+v['amp']+1.5); own=[(p,np.where(ok&(se=='mf')&(no==p))[0]) for p in ps]; own=[(p,i[0]) for p,i in own if len(i)]
    k=ok&~((se=='mf')&(y>1925)&(y<1929))&(abs(t-T0)<5000)
    if not own or k.sum()<(150 if v['type']=='EA' else 40): return []
    z=eb.template(v,t[k],m[k],T0)
    if z is None or np.ptp(z[1])<2.5*z[2]: return []
    f,G,sd,_=z; return [(p,v['name'],np.log(.93*np.exp(-.5*((m[i]-G[(((t[i]+H/24-T0)*f)%1*400).astype(int)%400])/sd)**2)/sd/2.507+.07/6)) for p,i in own]
if __name__=='__main__':
    P=[10594,10584]; V={}
    for R in('rnd','tb','.'):
        for v in json.load(open(f'{S}/{R}/show/ebvars.json')): V[v['name']]=v
    with ProcessPoolExecutor(6) as ex: O=[x for o in ex.map(one,[(v,P) for v in V.values()],chunksize=8) for x in o]
    for p in P:
        q=[x[2] for x in O if x[0]==p]; L=np.sum(q,0); b=L.copy(); print('mf%d'%p,'stars',len(q),'logged',(D['mf%d'%p]['exposures'] or [{}])[0].get('datetime'),'n exposures',len(D['mf%d'%p]['exposures'] or []),'at 0 h %.1f, at +6.51 %.1f relative to best'%(L[np.argmin(abs(H))]-L.max(),L[np.argmin(abs(H-6.51))]-L.max()))
        for _ in range(5): j=int(np.argmax(b)); print('    %+8.1f h (%+.2f d) lnL %+.1f'%(H[j],H[j]/24,b[j]-L.max())); b[abs(H-H[j])<5]=-1e9
