"""Trail length of each identified asteroid, without using the logged exposure time.
Model: the average image of stars of similar peak on the same cutout, smeared by a straight line of length L along the predicted motion. Free: L, position, brightness, background. Exposure = L / predicted speed.
Control: the same fit on stars of similar peak that were not used for the average (their true L is 0). usage: trfit.py out.json"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,glob,os,numpy as np
from concurrent.futures import ProcessPoolExecutor
from astropy.io import fits; from astropy.wcs import WCS
from scipy.ndimage import shift,maximum_filter,gaussian_filter,map_coordinates
from scipy.optimize import least_squares
S=bdpaths.DATA+'/trail/'
def one(o):
    f=f"{S}cut/{o['plate']}_{o['name'].split()[0]}.fits"; r=dict(o)
    if not os.path.exists(f): r['fail']='no cutout'; return r
    h=fits.open(f)[0]; D=h.data.astype(float); w=WCS(h.header); g=D[np.isfinite(D)&(D!=0)]
    # sky on this scan can be the high or the low side: make images positive
    med=np.median(g);
    if np.percentile(g,99.9)-med<med-np.percentile(g,.1): D=med-D+med
    c=np.cos(np.radians(o['dec'])); p0=np.array(w.all_world2pix(o['ra'],o['dec'],0)); p1=np.array(w.all_world2pix(o['ra']+o['vra']/3600/c,o['dec']+o['vdec']/3600,0)); v=p1-p0; sp=np.hypot(*v); u=v/sp; asp=np.hypot(o['vra'],o['vdec'])/sp
    r.update(speed=float(sp*asp),pix=float(asp))  # trail lengths up to 2.6 h are tried
    # catalogued stars on the cutout (DASCH detections matched to its star catalogue): masked in every fit
    cat=[]; root=bdpaths.DATA+'/'+o['root']
    for q in glob.glob(f"{root}/show/{o['plate']}/*_*.json"):
        d=json.load(open(q))
        if isinstance(d,list): cat+=[(float(x[2]),float(x[3])) for x in d if x[2] and x[4] and abs(float(x[3])-o['dec'])<.25 and abs((float(x[2])-o['ra']+180)%360-180)*c<.25]
    cat=np.array(sorted(set(cat))).reshape(-1,2); CX,CY=np.array(w.all_world2pix(cat[:,0],cat[:,1],0)) if len(cat) else (np.array([]),np.array([])); r['ncat']=len(cat)
    HW=int(np.clip(round(30/asp+0.5*2.6*sp),12,70)); sky=np.median(D); mad=1.4826*np.median(abs(D-sky)); sm=gaussian_filter(D,1.2); ny,nx=D.shape
    def cen(x,y,rad=5/asp):
        xi,yi=int(round(x)),int(round(y)); R=max(3,int(round(rad)))
        if xi-R<0 or yi-R<0 or xi+R>=nx or yi+R>=ny: return None
        t=sm[yi-R:yi+R+1,xi-R:xi+R+1]; j=np.unravel_index(np.argmax(t),t.shape); return xi-R+j[1],yi-R+j[0],t.max()
    a=cen(*p0)
    if a is None: r['fail']='edge'; return r
    pk=a[2]-sky; r['snr']=float(pk/mad)
    M=(sm==maximum_filter(sm,size=max(5,int(12/asp))))&(sm-sky>.45*pk)&(sm-sky<2.6*pk); Y,X=np.where(M); B=np.argwhere((sm==maximum_filter(sm,size=5))&(sm-sky>max(.15*pk,4*mad)))
    st=[]
    for x,y in zip(X,Y):
        if not(HW+2<=x<nx-HW-2 and HW+2<=y<ny-HW-2) or np.hypot(x-a[0],y-a[1])*asp<20: continue
        q=np.hypot(B[:,1]-x,B[:,0]-y)*asp
        if ((q>.5*asp)&(q<16)).sum(): continue
        st.append((x,y))
    if len(st)<6: r['fail']='too few comparison stars %d'%len(st); return r
    st=sorted(st,key=lambda q:np.hypot(q[0]-a[0],q[1]-a[1]))[:50]; hw=int(round(16/asp)); G=np.arange(-HW,HW+1); GX,GY=np.meshgrid(G,G)
    def stamp(x,y): return D[int(y)-HW:int(y)+HW+1,int(x)-HW:int(x)+HW+1]
    pr=[]                                          # recentred, normalised star stamps
    for x,y in st:
        t=stamp(x,y)-sky; k=np.hypot(GX,GY)<6/asp; q=np.clip(t,0,None)*k; dx,dy=(q*GX).sum()/q.sum(),(q*GY).sum()/q.sum(); t=shift(t,(-dy,-dx),order=3,mode='nearest'); rim=np.hypot(GX,GY); t=t-np.median(t[(rim>13/asp)&(rim<18/asp)]); t=np.where(rim<14/asp,t,0); s=t[rim<6/asp].sum();
        if s>0: pr.append(t/s)
    pr=np.array(pr)
    def smear(P,L):
        n=max(3,int(np.ceil(L*2))|1); e=np.linspace(-.5,.5,n)*L; Z=np.zeros_like(P)
        for q in e: Z+=map_coordinates(P,[GY+HW-q*u[1],GX+HW-q*u[0]],order=1,mode='constant')
        return Z/n
    LG=np.r_[0,np.geomspace(.6,1,1)*2/asp,np.arange(4,min(2.6*sp*asp,2*HW*asp*.8),2)/asp]
    def fit(P,x,y,full=False):
        t=stamp(x,y)-sky; al=GX*u[0]+GY*u[1]; ac=-GX*u[1]+GY*u[0]; m=(abs(ac)<11/asp)&(abs(al)<11/asp+1.35*sp*.98); best=[]
        for a_,b_ in zip(CX-int(x),CY-int(y)):
            if max(abs(a_),abs(b_))<HW+10 and np.hypot(a_-(x-int(x)),b_-(y-int(y)))*asp>5: m&=np.hypot(GX-a_,GY-b_)>8.5/asp
        if m.sum()<60: return (np.nan,)*5+((0,0,0,0,0),0)
        tm=t[m]; GA=al[m]/HW; GC=ac[m]/HW
        def res(q,L,F):
            Z=map_coordinates(F,[GY+HW-q[1],GX+HW-q[0]],order=1,mode='constant')[m]; A=np.c_[Z,np.ones(len(Z)),GA,GC]; k,*_=np.linalg.lstsq(A,tm,rcond=None); return tm-A@k,k
        for L in LG:
            F=smear(P,L); z=least_squares(lambda q:res(q,L,F)[0],[0,0],bounds=([-5/asp]*2,[5/asp]*2),diff_step=.05,max_nfev=25); e,k=res(z.x,L,F); best.append((float((e*e).sum()),L,z.x[0],z.x[1],k[0]))
        C=np.array([q[0] for q in best]); j=int(np.argmin(C)); n=m.sum(); s2=C[j]/n; nc=max(1.,NC); chi=(C-C[j])/s2/nc; L=LG[j]
        if 0<j<len(LG)-1:
            q=np.polyfit(LG[j-1:j+2],C[j-1:j+2],2); L=float(np.clip(-q[1]/2/q[0],LG[j-1],LG[j+1])) if q[0]>0 else L
        ok=LG[chi<1]; lo=np.interp(1,chi[:j+1][::-1],LG[:j+1][::-1]) if j and chi[0]>1 else 0.; hi=np.interp(1,chi[j:],LG[j:]) if j<len(LG)-1 and chi[-1]>1 else LG[-1]; return L,lo,hi,float(np.sqrt(s2)),float(chi[0]),best[j],int(n)
    # noise correlation length from empty sky
    bl=[]; rg=np.random.default_rng(1)
    for _ in range(400):
        x,y=rg.integers(HW+2,nx-HW-2),rg.integers(HW+2,ny-HW-2)
        if (np.hypot(B[:,1]-x,B[:,0]-y)*asp<18).sum()==0: bl.append(D[y-5:y+6,x-5:x+6]-np.median(D[y-5:y+6,x-5:x+6]))
        if len(bl)>=40: break
    if len(bl)>=5: b=np.array(bl); c0=(b[:,3:8,3:8]**2).mean(); NC=float(np.clip(sum((b[:,3:8,3:8]*b[:,3+i:8+i,3+j:8+j]).mean() for i in range(-3,4) for j in range(-3,4))/max(c0,1e-9),1,30))
    else: NC=6.
    P=np.median(pr,0); P=P/P[np.hypot(GX,GY)<6/asp].sum(); L,lo,hi,rms,d0,b,n=fit(P,p0[0],p0[1])
    if not np.isfinite(L): r['fail']='masked by stars'; return r
    r['npix']=n
    r.update(L=L*asp,Llo=lo*asp,Lhi=hi*asp,t=L/sp*60,tlo=lo/sp*60,thi=hi/sp*60,dchi_star=d0,rms=rms/pk,nstar=len(pr),nc=NC,shift=float(np.hypot(b[2],b[3])*asp))
    k=np.hypot(GX,GY); q=P*(k<8/asp); r['fwhm']=float(2.355*np.sqrt(max((np.clip(q,0,None)*(k**2)).sum()/np.clip(q,0,None).sum()/2,0))*asp)
    ctl=[]
    for i in range(min(8,len(pr))):
        Q=np.median(np.delete(pr,i,0),0); ctl.append(fit(Q/Q[k<6/asp].sum(),*st[i])[0]*asp)
    r['ctl']=ctl; return r
if __name__=='__main__':
    J=[o for f in sorted(glob.glob(S+'pos/*.json')) for o in json.load(open(f))]; J=J[::int(sys.argv[2])] if len(sys.argv)>2 else J
    with ProcessPoolExecutor(7) as ex: Z=list(ex.map(one,J))
    json.dump(Z,open(bdpaths.root(sys.argv[1]),'w')); print('fitted',sum('t' in z for z in Z),'of',len(Z),'| failed:',[(z['plate'],z['name'],z['fail']) for z in Z if 'fail' in z])
