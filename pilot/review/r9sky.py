"""PROTOCOL-review9.md, check 2: logged exposures that fail the night limits at the plate's own site but pass at another Harvard site, and how far the wrong site moves an asteroid. usage: r9sky.py"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H+'/..',H+'/../moon']; import bdpaths
import numpy as np
s=open(H+'/../moon/habits.py').read().split('\n'); exec('\n'.join(s[:next(k for k,l in enumerate(s) if l.startswith('k=np.arange'))]))      # exposures and hemispheres as in r3sky.py
RE=4.26352e-5; K=list(st); base=(sca<=450)&(lim>=13); amb={a for a,(n,o) in tab.items() if min(n,o)>.02*max(n+o,1) or n+o<20}; q=base&~np.isin(ser,list(amb)); P={k:(st[k]['sun']<-12)&(st[k]['alt']>20) for k in K}; own=np.any([(site==k)&P[k] for k in K],0); other=np.any([(site!=k)&P[k] for k in K],0)
def place(k):
    a,o=L.SITES[k]; th=np.radians((280.46061837+360.98564736629*(jd-2451545.)+o)%360); a=np.radians(a); return RE*np.c_[np.cos(a)*np.cos(th),np.cos(a)*np.sin(th),np.full(len(jd),np.sin(a))]
c=np.c_[np.cos(np.radians(de))*np.cos(np.radians(ra)),np.cos(np.radians(de))*np.sin(np.radians(ra)),np.sin(np.radians(de))]; R={k:place(k) for k in K}; me=np.sum([(site==k)[:,None]*R[k] for k in K],0); x=q&~own&other; d=[]
for i in np.where(x)[0]:
    v=[me[i]-R[k][i] for k in K if P[k][i] and k!=site[i]]; d.append(min(np.degrees(np.linalg.norm(w-(w@c[i])*c[i])/1.5)*3600 for w in v))
print('exposures',q.sum(),'; fail at their own site',(q&~own).sum(),'(%.2f%%)'%(100*(q&~own).sum()/q.sum()),'; of these pass at another site',x.sum(),'(%.2f%%), at none'%(100*x.sum()/q.sum()),(q&~own&~other).sum())
print('shift of an asteroid at 1.5 au from the nearest allowed wrong site: median %.1f arcsec, %.1f to %.1f; above 4 arcsec on %d'%(np.median(d),min(d),max(d),sum(v>4 for v in d)))
