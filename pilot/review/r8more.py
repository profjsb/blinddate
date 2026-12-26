"""PROTOCOL-review8.md: scatter of the templates with and without filtered training plates (check 3), and the demonstration plates under the changes (checks 1 to 4).
usage: r8more.py scatter R plate Vlim | scattersum | demo plate"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..']; import bdpaths
import json,glob,numpy as np, r8comb as R8, r8blue as B8
D=bdpaths.DATA; M,*a=sys.argv[1:]
if M=='scatter':
    R,p,V=a; o={}
    for on in(False,True): R8.MEM.clear(); B8.LOG.clear(); B8.ON=on; R8.setup(R,p,V,'',True); o[on]={k:list(v) for k,v in B8.LOG.items()}
    os.makedirs(D+'/rv8/scatter',exist_ok=True); json.dump(dict(all=o[False],blue=o[True]),open(f'{D}/rv8/scatter/{p}.json','w'))
if M=='scattersum':
    X=[]; n=[0,0]; lost=0
    for f in glob.glob(D+'/rv8/scatter/*.json'):
        q=json.load(open(f)); n[0]+=len(q['all']); n[1]+=len(q['blue']); X+=[(q['all'][k][0],q['blue'][k][0],q['all'][k][1],q['blue'][k][1],k,os.path.basename(f)[:-5]) for k in q['all'] if k in q['blue']]
    x=np.array([v[:4] for v in X]); print('templates',n,'; in both',len(X),'; scatter median %.3f -> %.3f mag; ratio median %.3f, 5%%-95%% %.3f-%.3f; measurements kept %.1f%% in total, below 80%% on %d templates'%(np.median(x[:,0]),np.median(x[:,1]),np.median(x[:,1]/x[:,0]),*np.quantile(x[:,1]/x[:,0],[.05,.95]),100*x[:,3].sum()/x[:,2].sum(),(x[:,3]<.8*x[:,2]).sum()))
if M=='demo':
    p=a[0]; R=D+'/rv6/demo'; V='%.3f'%json.load(open(R+'/show/win.json'))[p]['vl']
    for on,name,ex,nr in((False,'unchanged',False,0.),(False,'exact',True,0.),(False,'near12',False,12.),(True,'all',True,12.)):
        if name in('unchanged','all'): R8.MEM.clear(); B8.ON=on; g=R8.setup(R,p,V,'',True)
        z=R8.run(g,ex,nr,'',p); s=g['W'][z['site']]; R8.Opt.exact,R8.Opt.near=ex,nr; x=np.arange(-120,121)/1440.; y=np.array([s.score(z['best']+q) for q in x]); w=np.exp(y-y.max()); w/=w.sum(); m=float((w*x).sum()); print(p,'%-9s peak %.1f lead %.1f, %d of %d asteroids, best minus log %+.0f min, mean %+.1f +- %.1f'%(name,z['peak'],z['margin'],z['nmatch'],z['npred'],z['minus_log']*1440,(z['minus_log']+m)*1440,1440*np.sqrt((w*(x-m)**2).sum())))
