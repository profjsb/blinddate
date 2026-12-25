"""Score PROTOCOL-review7.md, checks 1 and 2, from the runs of r7min.py. usage: r7score.py"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,collections,numpy as np
D=bdpaths.DATA; L=lambda f:json.load(open(f)); N={'rnd':'Test 1','tb':'Test 2','nw':'Test 3','na':'Test 4','mo':'Test 5'}; C3=('mirror','flip','rot')
base=lambda r,p,c='':L(f'{D}/moon/mo/moon_none/{p}{c}.json' if r=='mo' else f'{D}/rv/{r}/lt_blind/{p}{c}.json')
def verdict(b,peaks): return ('right' if abs(b.get('minus_log',99))<=.5 else 'wrong') if b['margin']>=4 and b['nmatch']>=1 and b['peak']>=max(peaks) else 'inconclusive'
T=collections.Counter(); ch=[]; dp=[]; dm=[]; dn=[]; dt=[]; R=[]
for r in N:
    for q in L(f'{D}/{r}/fresh/sample.json'):
        p=q['plate']; f=f'{D}/rv7/min/{r}/{p}.json'
        if not os.path.exists(f): T['old','inconclusive']+=1; T['new','inconclusive']+=1; print('not run',p); continue
        b=base(r,p)['both']; nl=[x[0] for c in C3 for x in base(r,p,'_'+c)['null']]; m=L(f); a,w=verdict(b,nl),verdict(m,m['null']); T['old',a]+=1; T['new',w]+=1; dp.append(m['peak']-b['peak']); dm.append((m['margin']-b['margin'],p)); dn.append(max(m['null'])-max(nl)); dt.append(abs(m['best']-b['best'])*1440 if abs(m['best']-b['best'])<.25 else np.nan)
        if a!=w: ch.append((N[r],p,a,w,round(b['margin'],2),round(m['margin'],2),round(m['peak'],2),round(max(nl),2),round(max(m['null']),2)))
        if a!='inconclusive': R.append((r,p,a,m))
dp,dn=np.array(dp),np.array(dn); g=np.array([x[0] for x in dm]); print('1.',{f'{k[0]} {k[1]}':v for k,v in sorted(T.items())}); print('   outcomes changed',ch); print('   plates',len(dp),'; peak changes by more than 0.01 on',(abs(dp)>.01).sum(),', largest %+.2f; lead by more than 0.01 on %d, largest %s; best broken search by more than 0.01 on %d, largest %+.2f; best night differs on %d'%(dp[np.argmax(abs(dp))],(abs(g)>.01).sum(),max(dm,key=lambda x:abs(x[0])),(abs(dn)>.01).sum(),dn[np.argmax(abs(dn))],np.isnan(dt).sum()))
low=[(N[r],p,a,round(m['inside'],2),round(m['rival_h'],1),round((m['minus_log']*24-(6.5117 if p in('mf10523',) else 0))*60,1),round(m['margin'],1)) for r,p,a,m in R if m['inside']<4]; print('2. reported plates',len(R),'; lead over times 1 to 6 hr away below 4 on',len(low),': (test, plate, outcome, lead inside, hours to the rival, min from the log, lead over other nights)'); [print('    ',x) for x in sorted(low,key=lambda x:x[3])]
q=[m for *_,a,m in R if a=='right']; s=np.array([m['set_min'] for m in q]); sp=np.array([m['span_min'] for m in q]); print('   right dates',len(q),'; 95%% set within 6 hr: median %.0f min, 5%%-95%% %.0f-%.0f, longest %.0f; in more than one piece on %d; contains the logged time on %d (%.0f%%), within 5 min of it on %d, farthest %.0f min'%(np.median(s),*np.quantile(s,[.05,.95]),s.max(),(sp>s+1).sum(),sum(m['log_in'] for m in q),100*np.mean([m['log_in'] for m in q]),sum(m['gap_min']<=5 for m in q),max(m['gap_min'] for m in q)))
ins=np.array([m['inside'] for m in q]); print('   lead inside the night: median %.1f, below 4 on %d of %d right dates'%(np.median(ins),(ins<4).sum(),len(q)))
for p in('i30090','rh05820','mc35264'):
    f=f'{D}/rv7/min/demo/{p}.json'
    if os.path.exists(f): m=L(f); print('   demonstration',p,'lead over other nights %.1f, inside the night %.1f (rival %+.1f hr), 95%% set %d min over %d, log inside %s (gap %.0f min), best minus log %+.0f min'%(m['margin'],m['inside'],m['rival_h'],m['set_min'],m['span_min'],m['log_in'],m['gap_min'],m['minus_log']*1440))
