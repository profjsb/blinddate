"""PROTOCOL-review8.md, checks 5, 6 and 7, from results on disk. usage: r8stats.py field | times | table | audit"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..']; import bdpaths
import json,csv,re,datetime,collections,numpy as np
D=bdpaths.DATA; L=lambda f:json.load(open(f)); C3=('_mirror','_flip','_rot'); N={'rnd':'Test 1','tb':'Test 2','nw':'Test 3','na':'Test 4','mo':'Test 5'}
base=lambda r,p,c='':L(f'{D}/moon/mo/moon_none/{p}{c}.json' if r=='mo' else f'{D}/rv/{r}/lt_blind/{p}{c}.json')
def verdict(b,peaks): return ('right' if abs(b.get('minus_log',99))<=.5 else 'wrong') if b['margin']>=4 and b['nmatch']>=1 and b['peak']>=max(peaks) else 'inconclusive'
def fields(r):
    """right dates in each field of a test"""
    F=collections.OrderedDict()
    for q in L(f'{D}/{r}/fresh/sample.json'):
        F.setdefault(q['field'],0)
        try: F[q['field']]+=verdict(base(r,q['plate'])['both'],[x[0] for c in C3 for x in base(r,q['plate'],c)['null']])=='right'
        except FileNotFoundError: pass
    return np.array(list(F.values()))
def boot(X,n=200000,seed=8):
    """95% interval of the pooled rate when whole fields are redrawn within each test"""
    rg=np.random.default_rng(seed); t=sum(x[rg.integers(0,len(x),(n,len(x)))].sum(1) for x in X); return np.quantile(t/(3*sum(map(len,X))),[.025,.975])
def perm(a,b,n=200000,seed=8):
    """two-sided permutation test of the difference in totals, whole fields exchanged"""
    rg=np.random.default_rng(seed); z=np.r_[a,b]; d=abs(a.sum()-b.sum()); s=np.array([z[rg.permutation(len(z))[:len(a)]].sum() for _ in range(n//10)]); return float(np.mean(abs(2*s-z.sum())>=d-1e-9))
if __name__=='__main__':
    M=sys.argv[1]
    if M=='field':
        a,b=fields('nw'),fields('mo'); print('Test 3 by field',a.tolist(),a.sum(),'; Test 5',b.tolist(),b.sum()); print('pooled %d of 60: 95%% interval by whole fields %.0f-%.0f%%'%(a.sum()+b.sum(),*100*boot([a,b])),'; Test 5 alone %.0f-%.0f%%'%tuple(100*boot([b])),'; Tests 3 against 5, fields exchanged: p=%.2f'%perm(a,b))
        x=np.r_[a,b]/3; m=x.mean(); ms=3*((x-m)**2).sum()/(len(x)-1); w=sum(3*v*(1-v) for v in x)/(2*len(x)); print('intraclass correlation over the 20 fields %.2f'%((ms-w)/(ms+2*w)))
    if M=='times':
        R=[]
        for r in N:
            for q in L(f'{D}/{r}/fresh/sample.json'):
                p=q['plate']; f=f'{D}/rv7/min/{r}/{p}.json'
                if os.path.exists(f):
                    m=L(f)
                    if verdict(base(r,p)['both'],[x[0] for c in C3 for x in base(r,p,c)['null']])=='right': R.append((m['set_min'],m['span_min'],p))
        s=np.array([x[:2] for x in R]); print('right dates',len(R),'; 95%% set in more than one piece on %d; length median %.0f min, over 60 min on %d: %s'%((s[:,1]>s[:,0]+1).sum(),np.median(s[:,0]),(s[:,0]>60).sum(),[x for x in R if x[0]>60]))
        for p in('i30090','rh05820','mc35264'): m=L(f'{D}/rv7/min/demo/{p}.json'); print('demonstration',p,'95%% set %d min within %.0f'%(m['set_min'],m['span_min']))
    if M=='table':
        t=open(bdpaths.PAPER+'/blinddate.tex').read(); t=t[t.index('\\label{tab:mf}'):]; W=re.findall(r'(1[01]\d{3})(?:/(\d))?(?:\$\^\{\\(\w+)\}\$)? & (\d\d)-(\d\d) (\d\d):(\d\d) & (?:(\d\d)-(\d\d) (\d\d):(\d\d)|([^&]*)) & ([^&\\]*)',t); d=[]; dec=[]
        for w in W:
            if w[7]: a,b=(datetime.datetime(1926,*map(int,w[i:i+4])) for i in(3,7)); d.append(((b-a).total_seconds()/60,w[0]))
            if w[3]=='12': dec.append((w[0],w[2],w[12].strip()))
        print(len(W),'rows,',len(d),'with a corrected time; difference in minutes:',dict(collections.Counter(x[0] for x in d)),'; rows named by the review:',[(p,x) for x,p in d if p in('10277','10370','10740')]); print('December plates',len(dec),'marked on',sum(x[1]=='ddagger' for x in dec),dec)
    if M=='audit':
        A=[x for x in csv.DictReader(open(bdpaths.RESULTS+'/mf/logbook/audit.csv')) if x['group']=='random']; C=list(csv.DictReader(open(bdpaths.RESULTS+'/mf/mf1926_corrected_times.csv'))); k=[c for c in C[0] if 'plate' in c.lower()][0]; n=collections.Counter(re.sub(r'\D','',x[k])[:5] for x in C); print('plates',len(n),'exposures',sum(n.values()),'; plates with more than one exposure',sum(v>1 for v in n.values()),'holding',sum(v for v in n.values() if v>1)); print('sampled plates',len(A),'; exposures read',[x['exposure'] for x in A].count('1'),'(all the first); sampled plates with more than one:',[(x['plate'],n[x['plate'][2:]]) for x in A if n[x['plate'][2:]]>1])
