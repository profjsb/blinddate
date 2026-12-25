"""Where was the 10-inch MF telescope? The shift of ebshift.py (eclipsing binaries, light curves without the MF plates of 1925-28, times referred to the Sun),
for plates grouped by where they may have been taken. A plate logged with Bloemfontein's longitude is early by 6.51 h if it was taken at Arequipa and by 6.34 h
if at Chuquicamata, Chile, where DASCH lists the telescope from November 1925 to February 1926. usage: mfsite.py [workers]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
W=int(sys.argv[1]) if len(sys.argv)>1 and sys.argv[1].isdigit() else 6; sys.argv=['ebshift.py','-helio']; import ebshift as E,json,numpy as np
from concurrent.futures import ProcessPoolExecutor
mf=lambda a,b:(lambda s,n,y:s=='mf' and a<=n<=b and n!=10848)
E.GR=[('Arequipa 1925 (mf09600-09922)',mf(9600,9922)),('Chuquicamata 1925-26 (mf09923-10103)',mf(9923,10103)),('run to November (mf10104-10992)',mf(10104,10992)),('December 1926 (mf10993-11002)',mf(10993,11002)),
      ('Bloemfontein 1927-29 (mf11003-)',lambda s,n,y:s=='mf' and n>11002 and y<1929.5),('A and AX 1926',lambda s,n,y:s in('ax','a') and 1926.29<y<1927)]
E.H=np.arange(-12,12.0001,.02); H=E.H; SL=1.0027379; A,C,B=71.55,68.929,-26.404
D={'none':0.,'Arequipa':(A-B)/15/SL,'Chuquicamata':(C-B)/15/SL,'Arequipa, logged as Chuquicamata':(A-C)/15/SL}
if __name__=='__main__':
    J={}
    for R in('rnd','tb','nw','.'):
        for v in json.load(open(f'{E.S}/{R}/show/ebvars.json')): J[v['name']]=v
    with ProcessPoolExecutor(W) as ex: O=[x for o in ex.map(E.one,J.values(),chunksize=4) for x in o]
    print({k:round(v,3) for k,v in D.items()})
    for g,(n,_) in enumerate(E.GR):
        q=[x for x in O if x[0]==g]
        if not q: print(n,'none'); continue
        U=sorted({x[1] for x in q}); by=[np.sum([x[4] for x in q if x[1]==u],0) for u in U]; L=np.sum(by,0); w=np.exp(L-L.max()); w/=w.sum(); mu=(w*H).sum(); sd=np.sqrt((w*(H-mu)**2).sum())
        rg=np.random.default_rng(1); bs=np.array([H[int(np.argmax(np.sum([by[i] for i in rg.integers(0,len(U),len(U))],0)))] for _ in range(300)]) if len(U)>3 else np.array([np.nan])
        print('%-38s %3d plates %4d measurements | shift %+.3f +- %.3f h (plates resampled +- %.3f) | lnL below the best:'%(n,len(U),len(q),mu,sd,1.4826*np.median(abs(bs-np.median(bs)))),{k:round(float(np.interp(h,H,L)-L.max()),1) for k,h in D.items()})
        if g==3:
            for u,l in zip(U,by): print('     ',u,sum(x[1]==u for x in q),'stars, best %+.2f h; Arequipa minus Chuquicamata %+.2f in lnL'%(H[int(np.argmax(l))],np.interp(D['Arequipa'],H,l)-np.interp(D['Chuquicamata'],H,l)))
