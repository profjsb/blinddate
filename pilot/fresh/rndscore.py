"""Apply the answer rule and score the random sample, exactly as in PROTOCOL-asteroids.md."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,os,sys,csv,numpy as np
from scipy.stats import beta
from astropy.time import Time
R=bdpaths.root(sys.argv[1]); Q=json.load(open(R+'/fresh/sample.json')); pm=json.load(open(R+'/show/pmr.json')); rows=[]; ctl=[]
def cp(k,n): return (0. if k==0 else beta.ppf(.025,k,n-k+1),1. if k==n else beta.ppf(.975,k+1,n-k)) if n else (0,1)
rd=lambda p,c='':json.load(open(f'{R}/show/rm_{p}{"_"+c if c else ""}.json')) if os.path.exists(f'{R}/show/rm_{p}{"_"+c if c else ""}.json') else None
for q in Q:
    p=q['plate']; o=pm[p]; r=dict(plate=p,series=''.join(c for c in p if c.isalpha()),logged=q['date'][:16],scale=q['scale'],lim=q['lim'],beta=q['beta'],n_expected=q['nexp'],pm_err_yr='' if not o else round(o['err'],2),pm_sig_yr='' if not o else round(o['sig'],2),log_in_window='' if not o else o['log_in'])
    m=rd(p)
    if not o or not m: r.update(result='no answer',why='no star date' if not o else 'NOT RUN'); rows.append(r); continue
    C=[rd(p,c) for c in('mirror','flip','rot')]; assert all(C),p; bc=max(c.get('peak',0) for c in C); t1,t2,t3=m['margin']>=5,m['peak']-bc>=3,m['nmatch']>=2; d=m['best']-m['logged']
    ctl+=[(p,c['ctl'],c.get('margin',0)>=5 and c.get('nmatch',0)>=2,c.get('peak',0),c.get('margin',0)) for c in C]
    rep=t1 and t2 and t3; r.update(peak=round(m['peak'],1),margin=round(m['margin'],1),best_control=round(bc,1),matched=m['nmatch'],predicted=len(m['matches']),best=Time(m['best'],format='jd').iso[:16],minus_log_d=round(d,4),minus_log_min=round(d*1440,1),sd_min=round(m['sd_min'],1),score_at_log='' if 'score_at_log' not in m else round(m['score_at_log'],1),at_log_predicted=len(m.get('at_log',[])),at_log_matched=sum(x[2]<12 for x in m.get('at_log',[])),night_at_log=any(m.get('night_at_log',[])) if 'night_at_log' in m else '')
    r['result']='no answer' if not rep else 'right' if abs(d)<=.5 else 'wrong'; r['why']='' if rep else ('log outside window' if not o['log_in'] else 'fails '+','.join(n for n,t in(('margin',t1),('controls',t2),('matches',t3)) if not t)); rows.append(r)
K=list(dict.fromkeys(k for r in rows for k in r)); csv.DictWriter(f:=open(R+'/show/random.csv','w',newline=''),K).writeheader(); csv.DictWriter(f,K).writerows(rows); f.close()
for r in rows: print(r['plate'],r['result'],r['why'],'| pm',r['pm_err_yr'],'+-',r['pm_sig_yr'],'| peak',r.get('peak'),'margin',r.get('margin'),'ctl',r.get('best_control'),'match',r.get('matched'),'/',r.get('predicted'),'| -log d',r.get('minus_log_d'),'min',r.get('minus_log_min'),'sd',r.get('sd_min'),'| at log',r.get('score_at_log'),r.get('at_log_matched'),'/',r.get('at_log_predicted'))
n=len(rows); g=sum(r['result']=='right' for r in rows); w=sum(r['result']=='wrong' for r in rows)
print('RIGHT %d/%d = %.0f%% (%.0f-%.0f)'%(g,n,100*g/n,*[100*x for x in cp(g,n)]),'| WRONG %d of %d reported (%.0f-%.0f%%)'%(w,g+w,*[100*x for x in cp(w,g+w)]),'| no answer',n-g-w)
print('not run',sum(r['why']=='NOT RUN' for r in rows),'| controls passing margin+matches: %d of %d'%(sum(c[2] for c in ctl),len(ctl)),[c for c in ctl if c[2]]); a=np.array([r['minus_log_min'] for r in rows if r['result']=='right'],float)
if len(a): print('minutes: median |d| %.1f, max %.1f, mean %+.1f'%(np.median(abs(a)),abs(a).max(),a.mean()),a.tolist())
