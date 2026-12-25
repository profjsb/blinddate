"""Second test of the WCS refit (PROTOCOL-wcs2.md): refit and tile-by-tile with pooling, same plates."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,os,re,csv,subprocess,numpy as np
from concurrent.futures import ProcessPoolExecutor
S=bdpaths.DATA; R=S+'/w2'; import wcsfit as W
Q=json.load(open(R+'/fresh/sample.json'))
def refit(a):
    q,null=a; from astropy.time import Time
    s,z,_=W.date(f"{R}/fresh/{q['field']}",q['plate'],shuffle=1 if null else None); y=Time(q['date']).decimalyear
    return None if z is None else dict(err=z['t']-y,s=1.7*max(z['formal'],z['jack']),n=z['n'],sig=z['sig'],order=z['order'])
if __name__=='__main__':
    from astropy.time import Time
    for q in Q:
        for i in range(36): json.load(open(f"{R}/fresh/{q['field']}/bar/tiles/{q['plate']}_{i}.json"))
    p=subprocess.run([sys.executable,bdpaths.code('pool.py'),R],capture_output=True,text=True); T={}
    for l in p.stdout.split('\n'):
        m=re.match(r'(\S+) (9|4) (.*)',l)
        if m: v=m[3].split(); T[m[1]]=float(v[3]) if 'too few' not in m[3] and len(v)>4 else None
    lev=json.load(open(R+'/fresh/pool/levels.json'))
    with ProcessPoolExecutor(8) as ex: F=list(ex.map(refit,[(q,0) for q in Q])); N=list(ex.map(refit,[(q,1) for q in Q])); 
    for q in Q:
        if lev[q['plate']]==36: T[q['plate']]=json.load(open(f"{R}/out_{q['plate']}.json"))['err']
    json.dump({q['plate']:dict(z or {},tile=T.get(q['plate'],'missing'),group=q['group'],lim=q['lim'],scale=q['scale'],field=q['field']) for q,z in zip(Q,F)},open(R+'/wall.json','w'))
    for q,z in zip(Q,F): print('%-8s %-15s %-9s %s lim %.1f scale %3d r %4.1f'%(q['plate'],q['field'],q['group'],q['date'][:4],q['lim'],q['scale'],q['r']),'refit %+6.2f +- %.2f n %5d N %d'%(z['err'],z['s'],z['n'],z['order']) if z else 'refit none','| tiles(%s)'%lev[q['plate']],T.get(q['plate'],'missing'))
    for g in('Fine deep','Shallow'):
        for nm,e in(('refit',[z['err'] if z else None for q,z in zip(Q,F) if q['group']==g]),('tiles',[T.get(q['plate']) for q in Q if q['group']==g])):
            a=np.array([x for x in e if x is not None],float); print('%-9s %s dated %d/%d med|e| %.2f rms %.2f <1yr %d <3yr %d'%(g,nm,len(a),len(e),np.median(abs(a)),np.sqrt((a**2).mean()),(abs(a)<1).sum(),(abs(a)<3).sum()))
        z=[x['err']/x['s'] for q,x in zip(Q,F) if x and q['group']==g]; print('   rms z %.2f'%np.sqrt(np.mean(np.square(z))))
    n=[abs(z['err']) for z in N if z]; print('null dated',len(n),'<3',sum(x<3 for x in n),'<5',sum(x<5 for x in n))
