"""Run the WCS refit on every plate of a list; errors against the log. Usage: wall.py old|new [-null]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,csv,os,numpy as np,time
from concurrent.futures import ProcessPoolExecutor
S=bdpaths.DATA; import wcsfit as W
f=lambda v:float(v) if v not in('',None) else np.nan; null='-null' in sys.argv; which=sys.argv[1]
def job(a):
    p,r,date,*_=a; from astropy.time import Time; t0=time.time(); y=Time(date).decimalyear
    try: s,z,_=W.date(r,p,shuffle=1 if null else None)
    except np.linalg.LinAlgError: z=None
    if z is None: return p,None
    e=W.check(s,z,W.sip(s,z)) if not null else (0,0)
    return p,dict(err=z['t']-y,s=1.7*max(z['formal'],z['jack']),n=z['n'],sig=z['sig'],order=z['order'],start=z['start']-y,sip=e[0],inv=e[1],sec=time.time()-t0)
def jobs():
    if which=='new': return [(q['plate'],f"{S}/mf/fresh/{q['field']}",q['date'],q['group'],None,None,q['lim'],q['scale']) for q in json.load(open(S+'/mf/fresh/sample.json'))]
    J=[]; scl={k:v['asec_mm'] for k,v in json.load(open(S+'/fresh/scales.json')).items()}
    for n,sj in(('res50','sample'),('res30','sample2')):
        Q={q['plate']:q for q in json.load(open(f'{S}/fresh/{sj}.json'))}
        for r in csv.DictReader(open(f'{S}/fresh/{n}.csv')): q=Q[r['plate']]; J.append((r['plate'],f"{S}/fresh/{q['field']}",q['date'],r['group'],f(r['frozen_err']),f(r['pooled_err']),f(r['lim']),f(r['scale'])))
    pm=json.load(open(S+'/rnd/show/pmr.json'))
    for q in json.load(open(S+'/rnd/fresh/sample.json')): J.append((q['plate'],f"{S}/rnd/fresh/{q['field']}",q['date'],'fine' if q['scale']<=205 else 'medium',np.nan,pm[q['plate']]['err'],q['lim'],q['scale']))
    yr={r['series']+r['platenum'].zfill(5):r['expdate'].rstrip('Z') for r in csv.DictReader(json.load(open(S+'/web/exps_m44.json'))) if r['expdate']}
    for r in csv.DictReader(open(S+'/bar/barron_comparison.csv')): J.append((r['plate'],S,yr[r['plate']],'barron',f(r['wide']),f(r['wide']),np.nan,98))
    return J
if __name__=='__main__':
    J=jobs(); t=time.time()
    with ProcessPoolExecutor(8) as ex: R=dict(ex.map(job,J))
    json.dump({j[0]:dict(R[j[0]] or {},old=j[5],group=j[3],lim=j[6],scale=j[7]) for j in J},open(f'{S}/mf/wall_{which}{"_null" if null else ""}.json','w')); print('%.0f s'%(time.time()-t),'slowest',max(r['sec'] for r in R.values() if r))
    def show(nm,L):
        a=np.array([R[j[0]]['err'] for j in L if R[j[0]]]); z=np.array([R[j[0]]['err']/R[j[0]]['s'] for j in L if R[j[0]]]); o=np.array([j[5] for j in L if j[5] is not None and np.isfinite(j[5])]); print('%-16s n %2d | refit dated %2d med|e| %5.2f rms %5.2f <1yr %2d <3yr %2d rms z %.2f'%(nm,len(L),len(a),np.median(abs(a)),np.sqrt((a**2).mean()),(abs(a)<1).sum(),(abs(a)<3).sum(),np.sqrt((z**2).mean())),'| tiles dated %2d med|e| %5.2f rms %5.2f <1yr %2d <3yr %2d'%(len(o),np.median(abs(o)),np.sqrt((o**2).mean()),(abs(o)<1).sum(),(abs(o)<3).sum()) if len(o) else '')
    if which=='old':
        show('barron',[j for j in J if j[3]=='barron']); show('fine deep',[j for j in J if j[3]=='fine' and j[6]>=15.5]); show('fine shallow',[j for j in J if j[3]=='fine' and j[6]<15.5]); show('medium',[j for j in J if j[3]=='medium']); show('patrol',[j for j in J if j[3]=='patrol']); show(' deep <=110',[j for j in J if j[3]=='fine' and j[6]>=15.5 and j[7]<=110]); show(' deep >110',[j for j in J if j[3]=='fine' and j[6]>=15.5 and j[7]>110])
    ok=[r for r in R.values() if r]; print('orders',{N:sum(r['order']==N for r in ok) for N in range(1,8)},'worst SIP vs fit %.2e arcsec, inverse %.3f px'%(max(r['sip'] for r in ok),max(r['inv'] for r in ok)))
