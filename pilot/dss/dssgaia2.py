"""Star lists for a DSS sample from STScI's Gaia DR3 cone service, written in the same columns, box and magnitude limit as dssget.py's VizieR query. The service states how many objects it found, so a cut-off list is caught.
usage: dssgaia2.py DIR SEED N workers [-check K: compare K existing VizieR lists instead]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,os,io,csv,subprocess,time,numpy as np; import dssget as G
from concurrent.futures import ThreadPoolExecutor
H=G.SZ/2+1.5       # half box, arcmin
def pull(q):
    k,a,b=q; mx=G.lim(a,b); t=f'{G.D}/gaia/{k}.csv2'
    for n in range(4):
        rc=G.curl(t,['-G','https://gsss.stsci.edu/webservices/vo/CatalogSearch.aspx','-d',f'RA={a}','-d',f'DEC={b}','-d',f'SR={H*2**.5/60+.002:.4f}','-d','CAT=GAIADR3','-d','FORMAT=CSV','-d',f'MAGRANGE=0,{mx}'],90)
        try:
            L=open(t).read().split('\n',1); m=int(L[0].split(':')[1]); R=[{c:(v or '').strip() for c,v in r.items() if c} for r in csv.DictReader(io.StringIO(L[1]))]
            if rc==0 and len(R)==m and m>0: break
        except Exception: pass
        time.sleep(1+2*n)
    else: return None
    finally_=os.path.exists(t) and os.remove(t); o=[]
    for r in R:
        g=r['phot_g_mean_mag']
        if not g or float(g)>=mx: continue
        x=((float(r['ra'])-a+180)%360-180)*np.cos(np.radians(b))*60; y=(float(r['dec'])-b)*60
        d=float(r['dec']); da=np.radians((float(r['ra'])-a+180)%360-180); c=np.sin(np.radians(b))*np.sin(np.radians(d))+np.cos(np.radians(b))*np.cos(np.radians(d))*np.cos(da); x=np.degrees(np.cos(np.radians(d))*np.sin(da)/c)*60; y=np.degrees((np.cos(np.radians(b))*np.sin(np.radians(d))-np.sin(np.radians(b))*np.cos(np.radians(d))*np.cos(da))/c)*60
        if abs(x)<=H and abs(y)<=H: o.append([r['source_id'],r['ra'],r['dec'],r['pmra'],r['pmdec'],r['ruwe'],g,r['bp_rp']])
    return o
def go(q):
    k=q[0]; f=f'{G.D}/gaia/{k}.tsv'
    if os.path.exists(f): return 0
    o=pull(q)
    if not o: return -1
    open(f+'.new','w').write('# STScI GAIADR3 cone, cut to the same box\n\nSource\tRA_ICRS\tDE_ICRS\tpmRA\tpmDE\tRUWE\tGmag\tBP-RP\n'+''.join('\t'.join(x)+'\n' for x in o)+'\n')
    if not os.path.exists(f): os.replace(f+'.new',f)
    return len(o)
if __name__=='__main__':
    if '-check' in sys.argv:
        Q=[q for q in G.P if os.path.exists(f'{G.D}/gaia/{q[0]}.tsv')]; Q=Q[::max(1,len(Q)//int(sys.argv[-1]))]
        def cmp(q):
            t0=time.time(); o=pull(q)
            if o is None: return q,'FAILED'
            V={}
            for l in open(f'{G.D}/gaia/{q[0]}.tsv'):
                x=[v.strip() for v in l.rstrip('\n').split('\t')]
                if len(x)==8 and x[0].isdigit(): V[x[0]]=x
            N={x[0]:x for x in o}; c=set(V)&set(N); fl=lambda v:float(v) if v else 0.
            return q[0],round(q[2]),'vizier',len(V),'stsci',len(N),'common',len(c),'max diff ra,dec mas %.2f pm %.4f G %.4f'%(max(max(abs(fl(V[s][i])-fl(N[s][i])) for i in(1,2)) for s in c)*3.6e6,max(max(abs(fl(V[s][i])-fl(N[s][i])) for i in(3,4)) for s in c),max(abs(fl(V[s][6])-fl(N[s][6])) for s in c)),round(time.time()-t0,1),'s'
        with ThreadPoolExecutor(int(sys.argv[4])) as ex:
            for r in ex.map(cmp,Q): print(*r)
        sys.exit()
    t0=time.time(); n=0; bad=0
    with ThreadPoolExecutor(int(sys.argv[4])) as ex:
        for r in ex.map(go,G.P):
            n+=1; bad+=r<0
            if n%200==0: print(n,'bad',bad,round(time.time()-t0),'s',flush=True)
    print('done',n,'bad',bad,round(time.time()-t0),'s')
