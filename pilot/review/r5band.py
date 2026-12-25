"""PROTOCOL-review5.md, check 1: can the filter fit tell wavelengths apart? Two further conditions on an answer (enough stars per unknown; every wavelength more than 100 nm away clearly
worse), applied to the plates of known filter, the test plates, and artificial fields without color information. usage: r5band.py [workers]   writes pilot/results/review5/band.json"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..']; import bdpaths
import json,csv,types,zlib,numpy as np; from concurrent.futures import ProcessPoolExecutor
D=bdpaths.DATA; SRC=bdpaths.code('passband.py'); _M={}; BAND=dict(blue=438.,yellow=545.,red=641.); FLOOR=.01
def mod(root):
    if root not in _M: a=sys.argv; sys.argv=['passband.py',root]; m=types.ModuleType('pb'); m.__file__=SRC; exec(compile(open(SRC).read(),SRC,'exec'),m.__dict__); sys.argv=a; _M[root]=m
    return _M[root]
def curve(P,s):
    """passband.curve with a floor on the residual scale, solved by normal equations; returns the scatter at each wavelength and the stars left per unknown"""
    y=s[:,-2]; t=s[:,-1].astype(int); ut=np.unique(t); Z=(t[:,None]==ut[None,1:]).astype(float); C=[]
    for i in range(P.shape[1]):
        x=P[:,i]; lo,hi=np.percentile(x,[2,98]); u=(x-lo)/max(hi-lo,1e-9); X=np.c_[np.ones(len(x)),u,u**2,u**3,*[np.clip(u-k,0,None)**3 for k in(.25,.5,.75)],Z]; w=np.ones(len(x))
        for _ in range(12): A=X*w[:,None]; b=np.linalg.lstsq(A.T@A,A.T@(y*w),rcond=1e-12)[0]; r=y-X@b; m=max(1.4826*np.median(abs(r)),FLOOR); w=1/np.sqrt(1+(r/(2*m))**2)
        C.append(np.sqrt(np.sum((w*r)**2)/np.sum(w**2)))
    return np.array(C),len(y)-len(ut)-6
def test(C,dof,LAM):
    """(best wavelength index, smallest n ln(S^2/Smin^2) more than 100 nm away)"""
    j=int(np.argmin(C)); far=abs(LAM-LAM[j])>100; return j,float(dof*2*np.log(max(C[far].min(),1e-9)/max(C[j],1e-9)))
new=lambda q:q['dof']>=20 and q['lr']>=9 and not q['edge']
def fit(m,s,boot):
    P=m.pred(s,'syn'); C,dof=curve(P,s); j,lr=test(C,dof,m.LAM); o=dict(n=len(s),dof=int(dof),lr=lr,edge=j in(0,len(C)-1),syn=float(m.best(C)) if np.ptp(C)>1e-12 else float(m.LAM[j]))
    if boot: rg=np.random.default_rng(1); b=[]; [b.append((lambda q:float(m.best(curve(m.pred(q,'syn'),q)[0])))(s[rg.integers(0,len(s),len(s))])) for _ in range(12)]; o['err']=float(1.4826*np.median(abs(np.array(b)-np.median(b))))
    return o
def go(a):
    g,root,p,lab,syn,err,art=a; m=mod(root); o=dict(set=g,plate=p,label=lab,syn0=syn,err0=err)
    try: s=m.stars(p)
    except ValueError: return o      # a tile without catalog stars: no fit then, no fit now
    if len(s)<40: return o
    s=s[np.isfinite(s[:,[4,5,6,7,8]]).all(1)]
    if len(s)<40: return o
    o.update(fit(m,s,False)); o['err']=err
    if art and syn and err is not None and err<30:
        L=m.LAM; P=m.pred(s,'syn'); i=int(np.argmin(abs(L-syn))); q=s.copy(); q[:,4:9]=P[:,i:i+1]+np.median(s[:,4:9]-P[:,i:i+1],0); o['mono']=fit(m,q,True)
        c=s[:,5]-s[:,7]; k=len(c)//5
        if k>=40: e=np.sort(c); w=e[k-1:]-e[:len(e)-k+1]; f=int(np.argmin(w)); q=s[(c>=e[f])&(c<=e[f+k-1])]; o['narrow']=dict(fit(m,q,True),width=float(w[f]))
    return o
if __name__=='__main__':
    J=[]; pb={o['plate']:o for n in('passband','passband_main') for o in json.load(open(f'{D}/bar/{n}.json'))}
    for r in csv.DictReader(open(bdpaths.RESULTS+'/passband.csv')):
        if r['label']!='none': b=pb.get(r['plate'],{}); J.append(('M44',D,r['plate'],r['label'],b.get('syn',float(r['lam_syn'])),b.get('syn_err',float(r['lam_syn_err'])),False))
    for q,b in zip(json.load(open(D+'/ff/sample.json')),json.load(open(D+'/ff/band.json'))): J.append(('Damon',f"{D}/ff/{q['field']}",q['plate'],q['color'],b.get('syn'),b.get('syn_err'),True))
    for r in('rnd','tb','nw','na','mo'):
        B=json.load(open(f'{D}/{r}/show/band.json'))
        for q in json.load(open(f'{D}/{r}/fresh/sample.json')): b=B.get(q['plate'],{}); J.append((r,f"{D}/{r}/fresh/{q['field']}",q['plate'],None,b.get('syn'),b.get('syn_err'),True))
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 10) as ex: R=list(ex.map(go,J,chunksize=2))
    json.dump(R,open(bdpaths.RESULTS+'/review5/band.json','w'),indent=0); near=lambda x:min(BAND,key=lambda c:abs(BAND[c]-x)); old=lambda o:o.get('n',0)>=40 and o.get('syn0') is not None and o['err0']<30
    print('refit against the saved wavelength: largest difference %.2f nm'%max(abs(o['syn']-o['syn0']) for o in R if o.get('syn0') and 'syn' in o))
    for g in('M44','Damon'):
        q=[o for o in R if o['set']==g]; a=[o for o in q if old(o)]; b=[o for o in a if new(o)]; ok=lambda o:o.get('syn0') is not None and near(o['syn0'])==o['label']; print(f'{g}: {len(q)} plates, {sum(map(ok,q)) if g=="M44" else ""} right if every fit counts; old rule answers {len(a)}, right {sum(map(ok,a))}; new rule answers {len(b)}, right {sum(map(ok,b))}; dropped',[(o['plate'],o['label'],round(o['syn0']),'right' if ok(o) else 'WRONG','dof %d lr %.1f'%(o['dof'],o['lr'])) for o in a if not new(o)])
    q=[o for o in R if o['set'] not in('M44','Damon')]; a=[o for o in q if old(o)]; print(f'test plates: {len(q)}; old rule answers {len(a)}, new rule {sum(map(new,a))}; dropped',[(o['set'],o['plate'],round(o['syn0']),'n %d dof %d lr %.1f'%(o['n'],o['dof'],o['lr'])) for o in a if not new(o)])
    for k,n in(('mono','every star the same spectral shape'),('narrow','the fifth with the most similar colors')):
        a=[o for o in R if k in o]; x=[o for o in a if o[k]['err']<30]; y=[o for o in x if new(o[k])]; e=lambda L:np.array([abs(o[k]['syn']-o['syn0']) for o in L]); print(f'{n}: {len(a)} fields; old rule answers {len(x)} ({100*len(x)/len(a):.0f}%), new rule {len(y)} ({100*len(y)/len(a):.0f}%)',*('; distance from the full fit, %s: median %.0f, largest %.0f nm, other band %d'%(t,np.median(e(L)),e(L).max(),sum(near(o[k]['syn'])!=near(o['syn0']) for o in L)) for t,L in(('old',x),('new',y)) if L),('; color range, median %.2f mag'%np.median([o[k]['width'] for o in a]) if k=='narrow' else ''))
