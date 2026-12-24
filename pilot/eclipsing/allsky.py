"""Complete all-sky VSX lists with a period, in magnitude slices small enough to stay under the row cap: DSCT, EB, EW. Reports any slice that is cut short. Files go to eb/all/."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import subprocess,os,time
from concurrent.futures import ThreadPoolExecutor
S=bdpaths.DATA; B=['0','12.5','13.5','14.2','14.8','15.3','15.7','16.1','16.4','16.7','17.0','17.25','17.5']
J=[(k,B[i],B[i+1]) for k in('DSCT','EB','EW') for i in range(len(B)-1)]
def go(a):
    """curl's exit code says whether the transfer finished (28 = timed out)"""
    k,lo,hi=a; o=f'{S}/eb/all/{k}_{lo}.tsv'; rc=1
    for n in range(4):
        c=['curl','-s','-f','-L','-m','170','-G','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv']
        for q in('-source=B/vsx/vsx',f'Type={k}*','Period=>0',f'max={lo}..{hi}','-out=OID,Type,max,min,l_min,f_min,RAJ2000,DEJ2000','-out.max=400000'): c+=['--data-urlencode',q]
        rc=subprocess.run(c+['-o',o]).returncode
        if rc==0: break
        time.sleep(1+n)
    n=sum(l.lstrip()[:1].isdigit() for l in open(o,errors='ignore')); return k,lo,n,'complete' if rc==0 and n<399000 else 'CUT SHORT rc=%d'%rc
t=time.time()
with ThreadPoolExecutor(4) as ex: Z=list(ex.map(go,J))
print(round(time.time()-t),'s'); print(*Z,sep='\n')
