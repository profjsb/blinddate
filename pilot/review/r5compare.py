"""PROTOCOL-review5.md, check 3: on plates where our positions and those of DASCH differ, whose agree with the catalog stars? usage: r5compare.py [plate...]"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..']; import bdpaths,json,glob,numpy as np,wcsfit as W
from scipy.spatial import cKDTree
D=bdpaths.DATA; K={o['plate']:o for o in json.load(open(bdpaths.RESULTS+'/review5/own.json'))}; Q={q['plate']:(r,q) for r in('rnd','tb','nw','na','mo') for q in json.load(open(f'{D}/{r}/fresh/sample.json'))}
for p in sys.argv[1:] or ('rh09385','bm01114','rh15244','rh12818','rb02068','rb01869','rh08079'):
    r,q=Q[p]; z=np.load(f'{D}/rv5/pos/{p}.npz'); pos={}
    for f in glob.glob(f'{D}/{r}/show/{p}/*_*.json'):
        d=json.load(open(f))
        if isinstance(d,list):
            for x in d:
                if x[2]: pos[round(float(x[0]),1),round(float(x[1]),1)]=(float(x[2]),float(x[3]))
    a=np.array([pos[tuple(k)] for k in z['px']]); A=W.tan(z['ra'],z['de'],q['ra'],q['dec']); B=W.tan(a[:,0],a[:,1],q['ra'],q['dec']); n=[];m=[];mx=[]
    for i in range(16):
        t=np.array([[float(v) for v in l.split(',')] for l in open(f'{D}/rv5/stars/{p}_{i}.csv').read().split('\n')[1:] if l]).reshape(-1,6); t=t[t[:,5]<q['lim']-.5]
        if len(t)<5: continue
        y=K[p]['t']-t[:,2]; s=W.tan(t[:,0]+t[:,3]/3.6e6*y/np.cos(np.radians(t[:,1])),t[:,1]+t[:,4]/3.6e6*y,q['ra'],q['dec']); f=lambda X:int((cKDTree(X).query(s)[0]<6).sum()); n.append((len(s),f(A),f(B)))
    print(p,'stars, within 6 arcsec of a detection by our map / by DASCH:',np.sum(n,0),'| by patch ours-DASCH',[x[1]-x[2] for x in n],'| rms',round(K[p]['rms'],2),'patches',K[p]['patches'])
