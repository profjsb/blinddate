import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,numpy as np
from scipy.stats import wilcoxon,mannwhitneyu
S=bdpaths.DATA; Q=json.load(open(S+'/mf/fresh/sample.json')); W=json.load(open(S+'/mf/wall_new.json')); F={q['plate']:json.load(open(f"{S}/mf/out_{q['plate']}.json")) for q in Q}; N=json.load(open(S+'/mf/wall_new_null.json'))
def show(nm,L):
    a=np.array([F[q['plate']]['err'] for q in L]); b=np.array([W[q['plate']]['err'] for q in L]); s=np.array([W[q['plate']]['s'] for q in L]); st=lambda e:'med|e| %.2f rms %.2f <1yr %d <3yr %d'%(np.median(abs(e)),np.sqrt((e**2).mean()),(abs(e)<1).sum(),(abs(e)<3).sum()); print('%-10s n %d | tiles %s | refit %s rms z %.2f | wilcoxon p %.3f'%(nm,len(L),st(a),st(b),np.sqrt(((b/s)**2).mean()),wilcoxon(abs(a),abs(b)).pvalue))
assert all('err' in W[q['plate']] for q in Q); show('all',Q)
for g in('MF near','MF far','Other far'): show(g,[q for q in Q if q['group']==g])
for f in dict.fromkeys(q['field'] for q in Q): show(f[:9],[q for q in Q if q['field']==f]); print('     refit errs',[(q['plate'],round(W[q['plate']]['err'],1),round(W[q['plate']]['s'],1)) for q in Q if q['field']==f])
g=lambda n:[abs(W[q['plate']]['err']) for q in Q if q['group']==n]; print('refit far>near p',mannwhitneyu(g('MF far'),g('MF near'),alternative='greater').pvalue,'MF far>other p',mannwhitneyu(g('MF far'),g('Other far'),alternative='greater').pvalue)
n=[abs(N[q['plate']]['err']) for q in Q if 'err' in N[q['plate']]]; print('null dated',len(n),'med',np.median(n),'<3yr',sum(x<3 for x in n),'<5yr',sum(x<5 for x in n))
