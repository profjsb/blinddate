"""Does steady telescope drift explain trails that miss the predicted direction? A drift d during the exposure stretches stars by d and turns an asteroid trail into v*T + d.
Models, same round patch: 0 = star image smeared along v (as trfit); +/- = round image smeared along v*T +/- d, with d measured from the stars only. One model per plate, by total chi2 of its asteroids; the log is not used to choose. usage: trdrift.py out.json"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,numpy as np
S=bdpaths.DATA+'/'
src=open(bdpaths.code('trfit.py')).read().split("if __name__=='__main__':")[0]; i=src.index("    ctl=[]\n")
src=src[:i]+'''
    if d0<=9: r['fail']='no clear trail'; return r
    RR=np.hypot(GX,GY)*asp; fz=RR<11
    def strk(vx,vy,a,p):                      # round image smeared along a vector (arcsec)
        n=max(3,int(np.ceil(np.hypot(vx,vy)/asp*1.5))|1); Z=np.zeros(GX.shape)
        for q in np.linspace(-.5,.5,n): Z+=np.exp(-(np.hypot(GX*asp-q*vx,GY*asp-q*vy)/a)**p)
        return Z/n
    def rs(q):
        F=strk(*q)[fz]; A=np.c_[F,np.ones(len(F))]; return P[fz]-A@np.linalg.lstsq(A,P[fz],rcond=None)[0]
    zz=min((least_squares(rs,[4*np.cos(h),4*np.sin(h),4.5,2.],bounds=([-25,-25,1.5,1.],[25,25,15,5.]),diff_step=.02) for h in (0,np.pi/3,2*np.pi/3)),key=lambda z:z.cost); d=zz.x[:2]; a0,p0_=zz.x[2:]
    r.update(drift=float(np.hypot(*d)),star_resid=float(np.sqrt(2*zz.cost/fz.sum())/P.max()),d_par=float(d@u),d_perp=float(-d[0]*u[1]+d[1]*u[0]),dx=float(d[0]),dy=float(d[1]))
    x,y=p0; t=stamp(x,y)-sky; m=RR<min(HW*asp,16+.65*L*asp)
    for a_,b_ in zip(CX-int(x),CY-int(y)):
        if max(abs(a_),abs(b_))<HW+10 and np.hypot(a_-(x-int(x)),b_-(y-int(y)))*asp>5: m&=np.hypot(GX-a_,GY-b_)>8.5/asp
    tm=t[m]; GA=GX[m]/HW; GC=GY[m]/HW; LT=np.arange(0,min(2.6*sp*asp,max(1.7*L*asp,30))+.1,3.); C=np.zeros((3,len(LT)))
    for k in range(3):
        for j,L_ in enumerate(LT):
            F=smear(P,L_/asp) if k==0 else strk(L_*u[0]+(3-2*k)*d[0],L_*u[1]+(3-2*k)*d[1],a0,p0_)
            def res(q):
                Z=map_coordinates(F,[GY+HW-q[1],GX+HW-q[0]],order=1,mode='constant')[m]; A=np.c_[Z,np.ones(len(Z)),GA,GC]; return tm-A@np.linalg.lstsq(A,tm,rcond=None)[0]
            C[k,j]=2*least_squares(res,[0,0],bounds=([-5/asp]*2,[5/asp]*2),diff_step=.05,max_nfev=25).cost
    s2=C.min()/m.sum()*max(1.,NC); r['chi']=[float((C[k].min()-C.min())/s2) for k in range(3)]; T3=[]
    for k in range(3):
        j=int(np.argmin(C[k])); q=LT[j]
        if 0<j<len(LT)-1: f3=C[k][j-1:j+2]; q=LT[j]+3*.5*(f3[0]-f3[2])/(f3[0]-2*f3[1]+f3[2])
        T3.append(float(q/(sp*asp)*60))
    r['T3']=T3; return r
'''
exec(src)
import multiprocessing as mp
if __name__=='__main__':
    mp.set_start_method('fork'); J=[o for f in sorted(glob.glob(S+'pos/*.json')) for o in json.load(open(f))]; J=[o for o in J if o['off']<6]
    with mp.Pool(7) as p: Z=p.map(one,J,chunksize=1)
    json.dump(Z,open(bdpaths.root(sys.argv[1]),'w')); print('done',sum('T3' in z for z in Z))
