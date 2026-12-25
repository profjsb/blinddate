import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,csv,numpy as np
from astropy.time import Time
S=bdpaths.root(sys.argv[1]); W=bdpaths.root(sys.argv[2]); sm=sys.argv[3] if len(sys.argv)>3 else 'sample'; Q=json.load(open(f'{S}/fresh/{sm}.json')); suf='' if sm=='sample' else '2'; rows=[]
for q in Q:
    p=q['plate']; o=json.load(open(f"{S}/fresh/{q['field']}/out{suf}.json"))[p]; y=float(Time(q['date'].replace(':60',':59')).decimalyear); nl=json.load(open(f"{S}/fresh/{q['field']}/out{suf}_null.json")).get(p); lv=json.load(open(f'{S}/fresh/pool{suf}/levels.json'))[p]
    po=o if lv==36 else json.load(open(f'{S}/fresh/pool{suf}/{p}/out.json'))[p]; g=lambda a:(a['t'],a['t']-y,1.7*max(a['formal'],a['jack']),a['n']) if a else (None,)*4
    rows.append(dict(plate=p,field=q['field'],group=q['group'],scale=q['scale'],lim=q['lim'],logged=round(y,3),**dict(zip(('frozen','frozen_err','frozen_sig','n'),g(o))),tiles_pooled=lv,**dict(zip(('pooled','pooled_err','pooled_sig','pooled_n'),g(po))),null=nl['t'] if nl else None))
w=csv.DictWriter(open(W,'w'),rows[0].keys()); w.writeheader(); w.writerows([{k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()} for r in rows])
def st(name,R,k):
    d=np.array([r[k+'_err'] for r in R if r[k] is not None]); s=np.array([r[k+'_sig'] for r in R if r[k] is not None]); z=abs(d/s); print(f'{name:22s} {k:6s} N {len(R):2d} fail {len(R)-len(d):2d} med|d| {np.median(abs(d)):.2f} rms {np.sqrt((d**2).mean()):.2f} median {np.median(d):+.2f} <1yr {(abs(d)<1).sum()} <3yr {(abs(d)<3).sum()} within1s {np.mean(z<1):.2f} 2s {np.mean(z<2):.2f} med sig {np.median(s):.2f} rmsz {np.sqrt(((d/s)**2).mean()):.2f}')
for k in('frozen','pooled'):
    st('all',rows,k)
    for g in('fine','medium','patrol'):
        R=[r for r in rows if r['group']==g]
        if R: st(g,R,k)
    F=[r for r in rows if r['group']=='fine']; st('fine deep lim>=15.5',[r for r in F if r['lim']>=15.5],k); st('fine shallow',[r for r in F if r['lim']<15.5],k)
    F2=[r for r in F if r[k] and r[k+'_sig']<2]; st('fine quoted<2yr',F2,k)
nn=[abs(r['null']-r['logged']) for r in rows if r['null']]; print('null N',len(nn),'median off',np.median(nn),'within 5 yr',sum(x<5 for x in nn))
