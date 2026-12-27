"""PROTOCOL-review10.md: scores of checks 1 and 2 (runs of r10comb.py in DATA/rv10), and checks 3 to 6 from results on disk. usage: r10stats.py score | fields | dss | night | scnc"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..']; import bdpaths
import json,csv,glob,collections,numpy as np; from r8stats import base,verdict,N,L,D,C3
def tests():
    """(test, plate) of all 150 random plates"""
    return [(r,q['plate']) for r in N for q in L(f'{D}/{r}/fresh/sample.json')]
def saved(r,p): return base(r,p)['both'],[x[0] for c in C3 for x in base(r,p,c)['null']]
def sep(a,b):
    """degrees between two fields named ra_dec"""
    r1,d1,r2,d2=np.radians([float(v) for f in(a,b) for v in f.split('_')[:2]]); return float(np.degrees(np.arccos(np.clip(np.sin(d1)*np.sin(d2)+np.cos(d1)*np.cos(d2)*np.cos(r1-r2),-1,1))))
def within(Z):
    """correlation of standardized errors within groups, with a 95% interval from redrawing whole groups"""
    a=np.concatenate(Z); m=a.mean(); G=[z-m for z in Z if len(z)>1]; s=np.array([(z.sum()**2-(z*z).sum())/(len(z)*(len(z)-1)) for z in G])/a.var(); rg=np.random.default_rng(1); return float(s.mean()),*np.quantile([s[rg.integers(0,len(s),len(s))].mean() for _ in range(4000)],[.025,.975])
def score():
    M=('base','strict','id1','id4'); V={m:collections.Counter() for m in('saved',)+M}; T={m:collections.defaultdict(collections.Counter) for m in M}; g={m:[] for m in M}; dt={m:[(0,'')] for m in M}; ch=[]; bad=[]; U=collections.defaultdict(list); S=collections.Counter()
    for r,p in tests():
        f=f'{D}/rv10/{r}/{p}.json'
        if not os.path.exists(f): [V[m].update(['inconclusive']) for m in V]; [T[m][N[r]].update(['inconclusive']) for m in M]; print('no run',p); continue
        b,n=saved(r,p); w0=verdict(b,n); V['saved'][w0]+=1; o=L(f); S.update(o['stars'])
        if abs(o['modes']['base']['real']['peak']-b['peak'])>1e-6: bad.append(p)
        for m in M:
            z=o['modes'][m]; w=verdict(z['real'],z['null']); V[m][w]+=1; T[m][N[r]][w]+=1; g[m].append((z['real']['margin']-b['margin'],p))
            if 'unassigned' in z: U[m].append((z['unassigned'],z['assigned']))
            if w==w0=='right': dt[m].append((abs(z['real']['minus_log']-b['minus_log'])*1440,p))
            if w!=w0: ch.append((m,N[r],p,w0,w,'lead %.1f -> %.1f, peak %.1f, best broken %.1f, matches %d -> %d'%(b['margin'],z['real']['margin'],z['real']['peak'],max(z['null']),b['nmatch'],z['real']['nmatch'])))
    print('base reproduces the saved peaks on all plates' if not bad else ('base DIFFERS',bad))
    for m,v in V.items():
        print('%-7s %d right, %d wrong, %d inconclusive'%(m,v['right'],v['wrong'],v['inconclusive']),end='')
        if m in M: x=np.array([a[0] for a in g[m]]); print('; by test',{k:'%d/%d/%d'%(c['right'],c['wrong'],c['inconclusive']) for k,c in T[m].items()},'; lead changes by over 1 on %d plates, largest %+.1f (%s); times of right dates by at most %.0f min (%s)'%((abs(x)>1).sum(),*max(g[m],key=lambda a:abs(a[0])),*max(dt[m])),end='')
        print()
    print('changed outcomes:',*(ch or ['none']),sep='\n   '); u={m:np.array(v,float) for m,v in U.items()}
    for m in('id1','id4'): print('%s: detections that lose their star, median %.0f per plate (at most %.0f), %.2f%% of those assigned; the background grows by %.1f%% in the median'%(m,np.median(u[m][:,0]-u['base'][:,0]),(u[m][:,0]-u['base'][:,0]).max(),100*(u[m][:,0]-u['base'][:,0]).sum()/u['base'][:,1].sum(),100*np.median(u[m][:,0]/u['base'][:,0]-1)))
    pm={}
    for f in glob.glob(D+'/*/show/lc/*.json')+glob.glob(D+'/eb/lc/*.json'):
        n=os.path.basename(f)[:-5]
        if n in pm or n not in {s.replace(' ','_').replace('/','_') for s in S}: continue
        try: x=next(x for x in csv.DictReader(L(f)) if x.get('pm_dec_masyr') and x.get('pm_ra_masyr'))
        except (StopIteration,TypeError,ValueError): continue
        pm[n]=float(np.hypot(float(x['pm_ra_masyr']),float(x['pm_dec_masyr'])))
    v=np.array(list(pm.values())); print('variable stars used:',len(S),'; with a proper motion in DASCH:',len(v),'; over 0.1 arcsec/yr: %d; median %.1f, largest %.0f mas/yr (%s)'%((v>100).sum(),np.median(v),v.max(),max(pm,key=pm.get)))
def fields():
    E=L(bdpaths.RESULTS+'/review3/epochs.json'); des={q['field'] for f in('fresh/sample.json','fresh/sample2.json','rnd/fresh/sample.json') for q in L(f'{D}/{f}')}; A=[]
    for r in('mf','w2','tb','nw','na','mo'):
        for q in L(f'{D}/{r}/fresh/sample.json'): e=E[q['plate']]; o=e.get('old'); A.append(dict(r=r,f=q['field'],s=q['scale'],l=q['lim'],e=o['t']-e['logged'] if o else np.nan,z=(o['t']-e['logged'])/o['sig'] if o else np.nan,d=min(sep(q['field'],x) for x in des)))
    print('design samples:',len(des),'fields away from M44')
    for n,X in(('held-out 80',[a for a in A if a['r'] in('mf','w2')]),('Tests 2-5',[a for a in A if a['r'] not in('mf','w2')])):
        print(n+': %d plates in %d fields, %d of these fields also in a design sample; nearest design field at %.1f deg or more'%(len(X),len({a['f'] for a in X}),len({a['f'] for a in X}&des),min(a['d'] for a in X)))
        for m,h in(('all',lambda a:True),('<=110, deep',lambda a:a['s']<=110 and a['l']>=15.5),('110-205, deep',lambda a:110<a['s']<=205 and a['l']>=15.5),('<=205, shallow',lambda a:a['s']<=205 and a['l']<15.5),('205-450',lambda a:a['s']>205)):
            Y=[a for a in X if h(a)]
            if not Y: continue
            e=np.abs([a['e'] for a in Y]); F=collections.defaultdict(list); [F[a['f']].append(abs(a['e'])) for a in Y if np.isfinite(a['e'])]; k=list(F.values()); rg=np.random.default_rng(1); b=np.quantile([np.median(np.concatenate([k[i] for i in rg.integers(0,len(k),len(k))])) for _ in range(4000)],[.025,.975]); print('   %-15s %3d plates in %2d fields, %d dated; median error %.2f yr (%.2f-%.2f, whole fields redrawn), %d within 3 yr, largest %.1f'%(m,len(Y),len({a['f'] for a in Y}),np.isfinite(e).sum(),np.nanmedian(e),*b,(e<3).sum(),np.nanmax(e)))
        z=np.array([a['z'] for a in X]); print('   errors over 3 sigma:',int((abs(z)>3).sum()))
def dss():
    a=sys.argv; sys.argv=['x','pilot/results/dss/main.json']; sys.path.append(H+'/../dss'); from dssshow import year; sys.argv=a
    cor={'XE217':1950+(136+.21-1)/365,'XE498':1954+151.2/365,'XE603':1954.0,'S075':1975+160.7/365,'S390':1976+151.6/366,'S402':1979+280.4/365,'S673':1983+280.5/365}; P=collections.defaultdict(list)      # true dates of the misdated plates, as in dssfinal.py
    for r in L(bdpaths.RESULTS+'/dss/main.json'): g=r['REGION']; t=cor[g] if g in cor and not (g=='S673' and r['SURVEY']!='SERC-EJ') else year(r['DATE-OBS']); P[(r['SURVEY'],g,r['PLATEID'],r['DATE-OBS'])].append((r['t']-t,max(r['formal'],r['jack'],.05)))
    print('cutouts',sum(map(len,P.values())),'plates',len(P),'; plates with two or more',sum(len(v)>1 for v in P.values())); print('correlation of the errors within a plate %.3f (95%% %.3f to %.3f)'%within([np.array([e/s for e,s in v]) for v in P.values()])); C=[]
    for k,v in P.items():
        if len(v)<2: continue
        e,s=np.array(v).T; w=1/s**2; m=(w*e).sum()/w.sum(); C.append((m,max(w.sum()**-.5,e.std()/(len(e)-1)**.5)))
        if k[1] in('XE217','S075','S390','S402') or k[:2]==('SERC-EJ','S673'): print('   %s: %d cutouts, combined epoch minus true %+.2f +- %.2f yr; %.2f if the errors were fully correlated'%(k[1],len(e),m,C[-1][1],(w*s).sum()/w.sum()))
    z=np.array([a/b for a,b in C]); print('combined epochs (weighted mean; error the larger of the inverse-variance error and the scatter of the cutouts): rms %.2f of the quoted error, within 1 sigma %.0f%%, within 2 sigma %.0f%%'%(np.sqrt((z*z).mean()),100*(abs(z)<1).mean(),100*(abs(z)<2).mean()))
def night():
    a=sorted((saved(r,p)[0]['pnight'],p,saved(r,p)[0]['margin']) for r,p in tests() if os.path.exists(f'{D}/rv10/{r}/{p}.json') and verdict(*saved(r,p))=='right'); v=np.array([x[0] for x in a]); print(len(v),'right dates; share of the probability of the whole window within 6 hr of the best time: smallest %.3f, median %.5f; under 0.95 on %d:'%(v[0],np.median(v),(v<.95).sum()),[x for x in a if x[0]<.95])
def scnc():
    o=L(bdpaths.RESULTS+'/eclipsing/stageseb_mc35264.json')
    for s in o['stages'][3:]: print('mc35264 with S Cnc kept, %-10s 95%% set %.3f d, best minus logged %+.4f d'%(s['stage'],s['days95'],s['best_minus_logged_d']))
    print('   mean of the asteroid posterior minus logged %+.1f min'%o['final_minus_logged_min'])
if __name__=='__main__': {'score':score,'fields':fields,'dss':dss,'night':night,'scnc':scnc}[sys.argv[1]]()
