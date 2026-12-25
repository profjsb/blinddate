"""Is each trail along the predicted motion? Refit with the direction free (every 10 deg, all lengths allowed), on a round patch so that no direction is favoured. usage: trang.py out.json"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,numpy as np
S=bdpaths.DATA+'/'
src=open(bdpaths.code('trfit.py')).read().split("if __name__=='__main__':")[0]
i=src.index("    ctl=[]\n"); src=src[:i]+'''
    if d0<=9: r['fail']='no clear trail'; return r
    x,y=p0; t=stamp(x,y)-sky; m=np.hypot(GX,GY)<min(HW,(11+.65*L*asp)/asp)
    for a_,b_ in zip(CX-int(x),CY-int(y)):
        if max(abs(a_),abs(b_))<HW+10 and np.hypot(a_-(x-int(x)),b_-(y-int(y)))*asp>5: m&=np.hypot(GX-a_,GY-b_)>8.5/asp
    tm=t[m]; GA=GX[m]/HW; GC=GY[m]/HW; LT=np.arange(6,max(1.5*L*asp,24)+.1,6)/asp; pa0=np.arctan2(u[1],u[0]); DA=np.arange(-90,90,10); C=[]
    def sm2(L,th):
        n=max(3,int(np.ceil(L*2))|1); Z=np.zeros_like(P)
        for q in np.linspace(-.5,.5,n)*L: Z+=map_coordinates(P,[GY+HW-q*np.sin(th),GX+HW-q*np.cos(th)],order=1,mode='constant')
        return Z/n
    for d in DA:
        k=[]
        for L_ in LT:
            F=sm2(L_,pa0+np.radians(d))
            def res(q):
                Z=map_coordinates(F,[GY+HW-q[1],GX+HW-q[0]],order=1,mode='constant')[m]; A=np.c_[Z,np.ones(len(Z)),GA,GC]; return tm-A@np.linalg.lstsq(A,tm,rcond=None)[0]
            k.append(2*least_squares(res,[0,0],bounds=([-5/asp]*2,[5/asp]*2),diff_step=.05,max_nfev=25).cost)
        C.append(min(k))
    C=np.array(C); j=int(np.argmin(C)); chi=(C-C[j])/(C[j]/m.sum())/max(1.,NC); a,b_,c_=chi[j-1],chi[j],chi[(j+1)%18]; dd=DA[j]+10*.5*(a-c_)/(a-2*b_+c_)
    # pixel angle -> sky position angle (north through east)
    def pa(th):
        q=w.all_pix2world([[p0[0]+5*np.cos(th),p0[1]+5*np.sin(th)]],0)[0]; return np.degrees(np.arctan2((q[0]-o['ra'])*c,q[1]-o['dec']))
    r.update(pred=float(pa(pa0)%180),best=float(pa(pa0+np.radians(dd))%180),chi_pred=float(chi[9]),chi_worst=float(chi.max()),width=float(10*((chi<1).sum())))
    return r
'''
exec(src)
from concurrent.futures import ThreadPoolExecutor
import multiprocessing as mp
if __name__=='__main__':
    mp.set_start_method('fork'); J=[o for f in sorted(glob.glob(S+'pos/*.json')) for o in json.load(open(f))]; J=[o for o in J if o['off']<6]
    with mp.Pool(7) as p: Z=p.map(one,J,chunksize=1)
    json.dump(Z,open(bdpaths.root(sys.argv[1]),'w')); G=[z for z in Z if 'best' in z]; w180=lambda a:(np.asarray(a)+90)%180-90
    for z in sorted(G,key=lambda z:-z['chi_worst']): print('%-8s %-18s %3.0f"/h len %5.1f fwhm %4.1f | PA predicted %5.0f fitted %5.0f diff %+4.0f | chi2: predicted %4.1f worst direction %4.0f'%(z['plate'],z['name'][:18],z['speed'],z['L'],z['fwhm'],z['pred'],z['best'],w180(z['best']-z['pred']),z['chi_pred'],z['chi_worst']))
    for n,q in(('all with a trail',G),('direction well measured (worst >25)',[z for z in G if z['chi_worst']>25]),('well measured and >=25"/h',[z for z in G if z['chi_worst']>25 and z['speed']>=25])):
        P=np.array([z['pred'] for z in q]); B=np.array([z['best'] for z in q]); f=lambda e:'median |diff| %.0f, within 15 deg %d, median signed %+.1f'%(np.median(abs(e)),(abs(e)<=15).sum(),np.median(e))
        print(n,len(q),'\n   predicted direction:',f(w180(B-P)),'\n   if E-W were flipped:',f(w180(B+P)),'\n   if pure E-W:        ',f(w180(B-90)),'\n   tilt from E-W, predicted: median %.0f, max %.0f deg'%(np.median(abs(w180(P-90))),abs(w180(P-90)).max()))
