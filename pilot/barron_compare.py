"""Head to head with Barron et al. 2008. Plates are paired to figure points by date; points sharing one plotted date are paired in order,
so within such a group the pairing is arbitrary but the group is not."""
import bdpaths
import json,csv,sys,datetime as dt,numpy as np
from scipy.optimize import linear_sum_assignment
S=bdpaths.arg(); F=json.load(open(S+'/barron/fig6.json')); W=json.load(open(S+'/bar/bar_full.json')); W.update(json.load(open(S+'/bar/m1.json'))); X=json.load(open(S+'/bar/bar_box.json')); X.update(json.load(open(S+'/bar/m2.json')))
date={}
for r in csv.DictReader(json.load(open(S+'/web/exps_m44.json'))):
    if r['expdate']: date.setdefault(r['series']+r['platenum'].zfill(5),r['expdate'][:10])
K=sorted(W); px=lambda t:4618-(t-1900)*42.3
def conv(s): d=dt.date.fromisoformat(s); return d.year+(d.month-1)/12+d.day/365
C=np.array([[min(abs(px(f['true'])-px(conv(date[k]))),30) for k in K] for f in F]); i,j=linear_sum_assignment(C)
rows=[]
for a,b in zip(i,j):
    if C[a,b]>1.5: print('no plate for',F[a]['set'],round(F[a]['true'],2)); continue
    f=F[a]; k=K[b]; e=(f['est']-f['true']) if f['est'] else -175.; grp=sum(abs(g['true']-f['true'])<.03 for g in F)
    rows.append(dict(plate=k,date=date[k],set=f['set'],shared=grp,barron=round(e,2),b_half=round((f['hi']-f['lo'])/2,2) if f['lo'] else None,wide=round(W[k]['t']-W[k]['log'],2),wide_err=round(1.7*max(W[k]['formal'],W[k]['jack']),2),same=round(X[k]['t']-X[k]['log'],2),n=W[k]['n']))
print('unused plate',set(K)-{r['plate'] for r in rows})
st=lambda v:'N %d  bias %+.2f  median|d| %.2f  rms %.2f  within 1 yr %d  worst %.1f'%(len(v),np.mean(v),np.median(np.abs(v)),np.sqrt(np.mean(np.square(v))),(np.abs(v)<=1).sum(),np.abs(v).max())
for t in('science','low','all'):
    q=[r for r in rows if t in('all',r['set'])]
    for n in('barron','same','wide'): print(f'{t:8s}{n:7s}',st(np.array([r[n] for r in q])))
q=[r for r in rows if r['shared']==1]; print('unambiguous pairs only',len(q)); [print('  ',n,st(np.array([r[n] for r in q]))) for n in('barron','same','wide')]
deep=[r for r in rows if r['n']>2900]; print('n>2900 stars',st(np.array([r['wide'] for r in deep])),[r['plate'] for r in deep])
print('closer than Barron on',sum(abs(r['wide'])<abs(r['barron']) for r in rows),'of',len(rows)); z=np.array([r['wide']/r['wide_err'] for r in rows]); print('within quoted 1 sigma %.2f  2 sigma %.2f'%((abs(z)<1).mean(),(abs(z)<2).mean()))
a=np.array([[r['barron'],r['wide']] for r in rows if r['barron']>-100]); print('corr of errors %.2f'%np.corrcoef(a.T)[0,1])
rows.sort(key=lambda r:r['date']); json.dump(rows,open(S+'/bar/compare.json','w'))
w=csv.DictWriter(open(S+'/bar/barron_comparison.csv','w'),rows[0].keys()); w.writeheader(); w.writerows(rows)
