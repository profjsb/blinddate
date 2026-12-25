"""Star-motion error against the field's distance from the plate centre, all fine-scale plates of the three fresh samples (frozen/pooled results as published)."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,numpy as np
from scipy.stats import spearmanr
S=bdpaths.DATA; f=lambda v:float(v) if v not in('',None) else np.nan; O=[]
def meta(root,q): return [x for x in csv.DictReader(json.load(open(f"{root}/{q['field']}/web/exps_m44.json"))) if x['series']+x['platenum'].zfill(5)==q['plate']][0]
for n,sj in(('res50','sample'),('res30','sample2')):
    Q={q['plate']:q for q in json.load(open(f'{S}/fresh/{sj}.json'))}
    for r in csv.DictReader(open(f'{S}/fresh/{n}.csv')):
        if r['group']!='fine': continue
        q=Q[r['plate']]; m=meta(S+'/fresh',q); fr=f(r['frozen_err']); O.append((r['plate'],q['field'],f(r['scale']),q['lim'],f(m['centerdist']),f(m['edgedist']),fr if np.isfinite(fr) else f(r['pooled_err']),f(r['frozen_sig']) if np.isfinite(fr) else f(r['pooled_sig'])))
pm=json.load(open(S+'/rnd/show/pmr.json'))
for q in json.load(open(S+'/rnd/fresh/sample.json')):
    if q['scale']>205: continue
    m=meta(S+'/rnd/fresh',q); O.append((q['plate'],q['field'],q['scale'],q['lim'],f(m['centerdist']),f(m['edgedist']),pm[q['plate']]['err'],pm[q['plate']]['sig']))
json.dump(O,open(S+'/fresh/offaxis.json','w')) if __name__=='__main__' else None
if __name__=='__main__':
    D=[o for o in O if o[3]>=15.5]
    for o in sorted(D,key=lambda o:(o[0][:2]!='mf',o[4])): print('%-9s %-14s %4.0f"/mm lim %.1f  r %4.1f cm = %4.2f deg  edge %4.1f  err %+5.2f +- %.2f'%(o[0],o[1],o[2],o[3],o[4],o[4]*10*o[2]/3600,o[5],o[6],o[7]))
    for nm,g in(('mf',[o for o in D if o[0][:2]=='mf']),('other',[o for o in D if o[0][:2]!='mf']),('all',D)):
        for lab,x in(('cm',[o[4] for o in g]),('deg',[o[4]*o[2] for o in g]),('edge',[o[5] for o in g])): print(nm,len(g),lab,'spearman |err|',spearmanr(x,[abs(o[6]) for o in g]))
