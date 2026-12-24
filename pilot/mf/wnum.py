import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,numpy as np,sys
from concurrent.futures import ProcessPoolExecutor
import wcsfit as W
S=bdpaths.DATA; R=json.load(open(S+'/mf/wall_old.json')); f=lambda v:float(v) if v else np.nan
def st(n,L):
    e=np.array([R[p]['err'] for p in L]); s=np.array([R[p]['s'] for p in L]); print('%-28s n %2d refit med %.2f rms %.2f <1 %d <3yr %d | quoted med %.2f'%(n,len(L),np.median(abs(e)),np.sqrt((e**2).mean()),(abs(e)<1).sum(),(abs(e)<3).sum(),np.median(s)))
st('barron',[p for p in R if R[p]['group']=='barron'])
for a in('res50','res30'):
    X=list(csv.DictReader(open(f'{S}/fresh/{a}.csv')))
    for n,c in(('fine deep',lambda r:r['group']=='fine' and f(r['lim'])>=15.5),('fine shallow',lambda r:r['group']=='fine' and f(r['lim'])<15.5),('medium',lambda r:r['group']=='medium'),('patrol',lambda r:r['group']=='patrol')):
        L=[r['plate'] for r in X if c(r)]
        if L: st(a+' '+n,L)
Q=json.load(open(S+'/rnd/fresh/sample.json'))
for n,c in(('fine deep',lambda q:q['scale']<=205 and q['lim']>=15.5),('fine shallow',lambda q:q['scale']<=205 and q['lim']<15.5),('medium',lambda q:q['scale']>205)): st('ecliptic '+n,[q['plate'] for q in Q if c(q)])
st('deep<=110',[p for p in R if R[p]['group']=='fine' and R[p]['lim']>=15.5 and R[p]['scale']<=110]); st('deep>110',[p for p in R if R[p]['group']=='fine' and R[p]['lim']>=15.5 and R[p]['scale']>110]); st('83_-5 fine',['mc40533','a14311'])
def dist(a):
    p,r=a; s=W.Fit(r,p); z=s.run(s.order()); z1=s.run(1); D=W.poly(s.u,z['order'])@z['B'][:len(W.powers(z['order']))]; A=W.poly(s.u,1); q=z['d']; h=D[q]-A[q]@np.linalg.lstsq(A[q],D[q],rcond=None)[0]; h2=D[q]-(lambda A:A@np.linalg.lstsq(A,D[q],rcond=None)[0])(W.poly(s.u[q],3)); return p,np.sqrt((h**2).sum(1).mean()/2),np.sqrt((h2**2).sum(1).mean()/2),z1['sig'] if z1 else np.nan,z['sig'],s.cv((1,2,3,5,7),t=None) if len(q)<4000 else None
if __name__=='__main__':
    J=[(q['plate'],f"{S}/{d}/{q['field']}") for d,sj in(('fresh','fresh/sample'),('fresh','fresh/sample2'),('rnd/fresh','rnd/fresh/sample')) for q in json.load(open(f'{S}/{sj}.json')) if q['scale']<=205 and q['lim']>=15.5]
    with ProcessPoolExecutor(8) as ex: O=list(ex.map(dist,J))
    h=np.array([o[1:5] for o in O]); print('deep plates: beyond-linear rms per axis median %.2f" (%.2f-%.2f); beyond cubic median %.3f" max %.2f; scatter linear-only %.2f -> %.2f'%(np.median(h[:,0]),h[:,0].min(),h[:,0].max(),np.median(h[:,1]),h[:,1].max(),np.nanmedian(h[:,2]),np.median(h[:,3])))
    cv=[o[5] for o in O if o[5]]; print('CV plates',len(cv),'best order counts',{N:sum(min(c,key=lambda n:c[n][0])==N for c in cv) for N in(1,2,3,5,7)},'mean score vs order 3',{N:round(np.mean([c[N][0]-c[3][0] for c in cv]),3) for N in(1,2,5,7)})
    R_=6378.137; pi=8.794143
    for D in(1.5,1.0,.1): print('Delta',D,'parallax per Earth radius %.1f", km per arcsec %.0f'%(pi/D,R_/(pi/D)))
    print('10 km at equator = %.0f s'%(10/.4651),'25"/h = %.1f mas/s'%(25000/3600),'S/N 50, FWHM 1": %.0f mas'%(1000/2.355/50),'LEO 1000 km: 1 km = %.0f"'%(206265/1000))
    