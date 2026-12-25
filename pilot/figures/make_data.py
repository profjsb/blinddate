"""Collect what the paper's figures need from the raw results into data/*.json, so that the drawing scripts need nothing else.
Reads the data folder (BLINDDATE_DATA) and its subfolder figwork/, which holds the clock readings (clock/), the per-plate shifts (shift/) and the shuffled control of the last 32 plates (null/), and rv2/stage/, the three plates step by step with strictly blind light curves (../review/r2demo.py)"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import csv,glob,json,os,re,shutil,sys,numpy as np
from astropy.time import Time
S,W=bdpaths.DATA,bdpaths.WORK; HERE=os.path.dirname(os.path.abspath(__file__)); D=HERE+'/data'; RES=os.path.dirname(HERE)+'/results'; SH=390.73/1440     # SH: Bloemfontein minus Arequipa, 97.95 deg of sidereal time
J=lambda f:json.load(open(f'{S}/{f}')); yr=lambda d:float(Time(d.rstrip('Z')).decimalyear)
def out(n,o): json.dump(o,open(f'{D}/{n}.json','w'),separators=(',',':')); print(n,os.path.getsize(f'{D}/{n}.json')//1024,'kB')
r2=lambda x,k=3:[round(float(v),k) for v in x]

# 1 three plates: posteriors by day after each clock, asteroid score by minute, cutout list
L=J('show/cut/list.json'); T={}
for p in('i30090','rh05820','mc35264'):
    d=json.load(open(f'{S}/rv2/stage/stage_{p}.json')); s=json.load(open(f'{S}/rv2/stage/score_{p}.json'))
    T[p]=dict(day0=d['day0'],logged=d['logged'],daily=[[float('%.4g'%v) for v in q] for q in d['daily']],stages=d['stages'],final=d['final_minus_logged_min'],final_sd=d['final_sd_min'],minutes=r2(s['minutes'],1),score=r2(s['score']),npul=s['npul'],neb=s['neb'],pul=s['pul'],eb=s['eb'],cut=[q for q in L if q[0]==p][:3],matches=d['matches'])
    for q in T[p]['cut']: shutil.copy(f'{S}/show/cut/{p}_{q[1]}.fits',D+'/cutouts/')
out('three_plates',T)

# 3 filter: scatter curves of three plates, fits of the 77 labelled ones
C={o['plate']:o for n in('passband','passband_main') for o in J(f'bar/{n}.json') if 'curve' in o}; q=[r for r in csv.DictReader(open(RES+'/passband.csv')) if r['label']!='none']; cur={}
for lab in('blue','yellow','red'):
    s=sorted((r for r in q if r['label']==lab),key=lambda r:float(r['lam_syn'])); m=np.median([float(r['lam_syn']) for r in s]); r=min((r for r in s if r['plate'] in C),key=lambda r:abs(float(r['lam_syn'])-m)); cur[lab]=dict(plate=r['plate'],curve=r2(C[r['plate']]['curve'],5))
out('filter',dict(wavelength=r2(np.arange(350,811,5.),0),curves=cur,plates=[(r['plate'],r['label'],float(r['lam_syn']),float(r['lam_syn_err'])) for r in q]))

# 4 star motions: (logged year, error) of every plate
old=J('mf/wall_old.json'); ex={r['series']+r['platenum'].zfill(5):r['expdate'] for r in csv.DictReader(J('web/exps_m44.json')) if r['expdate']}; B=list(csv.DictReader(open(RES+'/barron_comparison.csv')))
G=dict(m44=[(r['plate'],yr(ex[r['plate']]),old[r['plate']]['err']) for r in B],fine=[],rest=[],barron=[(r['plate'],float(r['barron'])) for r in B])
for f,s in(('mf/wall_new.json','mf/fresh/sample.json'),('w2/wall.json','w2/fresh/sample.json')):
    Q={q['plate']:q for q in J(s)}
    for p,v in J(f).items(): G['fine' if v['group']=='Fine deep' else 'rest'].append((p,yr(Q[p]['date']),v['err']))
Q={q['plate']:q for q in J('mf/fresh/sample.json')}; G['shuffled']=[(p,yr(Q[p]['date']),v['err']) for p,v in J('mf/wall_new_null.json').items()]+[(p,v['log'],v['t']-v['log']) for p,v in J('bar/rerun_null.json').items()]+[(q['plate'],yr(q['date']),v['err']) for q in J('w2/fresh/sample.json') for v in [json.load(open(W+'/null/w2_null.json'))[q['plate']]]]
X=[]
for f in('mf/wall_old.json','mf/wall_new.json','w2/wall.json'):
    for p,r in J(f).items():
        if 'err' in r and r['group'] not in('barron','medium','patrol') and r['lim']>=15.5 and r['scale']<=205: X.append((p,r['scale'],round(r['sig'],4),round(abs(r['err']),4)))
G['scatter']=X; out('star_motions',G)

# 5, 7 every matched asteroid read alone; outcome and number of asteroids seen on every random plate
def verdict(R,k,p):
    q=J(f'{R}/show/{k}_{p}.json')['both']; top=max(x[0] for c in('mirror','flip','rot') for x in J(f'{R}/show/{k}_{p}_{c}.json')['null']); e=q['minus_log']-(SH if p=='mf10523' else 0)
    return (('right' if abs(e)<=.5 else 'wrong') if q['margin']>=4 and q['nmatch']>=1 and q['peak']>=top else 'none'),q['minus_log']
A=[]; O=[]
for f in sorted(glob.glob(W+'/clock/*.json')):
    d=json.load(open(f)); p=d['plate']; R=d['root']; v=('example',0) if R=='.' else verdict(R,'lt',p); test=dict(rnd=1,tb=2,nw=3).get(R,0)
    if v[0] in('right','example') and d['ast']: A.append(dict(plate=p,test=test,year=int(Time(d['logged'],format='jd').iso[:4]),exposure=d['exp'],corrected=p=='mf10523',ast=[dict(name=a['name'],V=a['V'],minutes=round(a['minutes']-(1440*SH if p=='mf10523' else 0),2),sd=round(a['sd'],2),cross=round(a['cross'],2),speed=round(a['speed'],2)) for a in d['ast']]))
    if R!='.': b=J(f'{R}/show/lt_{p}.json'); Z=d['at_best'] if p=='mf10523' else d['at_log']; O.append(dict(plate=p,test=test,outcome=v[0],minus_log=v[1],predicted=len(Z),seen=sum(x[2]<12 for x in Z),npul=b['npul'],neb=b['neb']))
out('asteroid_times',A)
m=json.load(open(W+'/clock/mc35264.json')); out('tracks',dict(exposure=m['exp'],ast=[a for a in m['ast'] if a['name'].split()[-1] in('Themis','Antiope','Kressmannia')]))

# 5b light curves folded on the fitted period (same code as the clocks, overexposed points left out)
import lteb,ltpuls as vc; PL=J('show/plates.json'); PM=J('show/pm.json')
def light(p,n,kind):
    V={v['name']:v for v in J('show/vars.json' if kind=='pulsating' else 'show/ebvars.json')}[n]; pm=PM[p]; s=1.7*max(pm['formal'],pm['jack'])*365.25; mu=2451545+(pm['t']-2000)*365.25; lo,hi=mu-3*s,mu+3*s; tc=.5*(lo+hi)
    r=lteb.curve(n) if kind=='eclipsing' else [x for x in csv.DictReader(J(f"show/lc/{n.replace(' ','_')}.json")) if x['date_jd']]; se=re.match('[a-z]+',p)[0]; no=int(p[len(se):]); tl=Time(PL[p][2].rstrip('Z')).jd; own=[x for x in r if x['series']==se and int(x['plate_number'])==no][0]
    r=[x for x in r if x['series'] not in vc.NONBLUE and not(x['series']==se and int(x['plate_number'])==no)]; t,m,e,dt,lim=(vc.arr(r,c) for c in('date_jd','magcal_magdep','magcal_local_rms','time_accuracy_days','limiting_mag_local'))
    g=np.isfinite(m)&(np.nan_to_num(e,nan=.5)<.4)&(np.nan_to_num(dt,nan=1)<=.02)&(t>lo-5000)&(t<hi+5000)&(m>V['max']-1.5)&(m<V['max']+V['amp']+1.5); g=vc.shallow(m,lim,g); t,m=t[g],m[g]
    if kind=='eclipsing': fr,Gm,sd,_=lteb.template(V,t,m,tc)
    else:
        K=5; base=np.ptp(t); f0=1/V['P']; fs=f0*(1+np.arange(-4e-5,4e-5,.12/base/f0)); fr=fs[int(np.argmin([vc.rob(vc.design((t-tc)*q,2),m)[1] for q in fs]))]; fs=fr+np.linspace(-1,1,21)*.12/base; fr=fs[int(np.argmin([vc.rob(vc.design((t-tc)*q,K),m)[1] for q in fs]))]; c,_=vc.rob(vc.design((t-tc)*fr,K),m); Gm=vc.design(np.linspace(0,1,400,endpoint=False),K)@c
    x0=np.arange(400)/400; p0=x0[int(np.argmax(Gm) if kind=='eclipsing' else np.argmin(Gm))]; h=lambda q:((((q-tc)*fr-p0+.5)%1)-.5)/fr*24; w=12/fr if kind=='pulsating' else min(6.,12/fr); k=abs(h(t))<w; q=np.linspace(-w,w,500)
    print(p,n,'period %.4f d, measured %.2f, curve there %.2f, points %d'%(1/fr,float(own['magcal_magdep']),np.interp((h(tl)/24*fr+p0)%1,x0,Gm,period=1),k.sum())); return dict(plate=p,name=n,period=1/fr,half=w,hours=r2(h(t)[k]),mag=r2(m[k]),curve_hours=r2(q),curve=r2(np.interp((q/24*fr+p0)%1,x0,Gm,period=1)),plate_hours=float(h(tl)),plate_mag=float(own['magcal_magdep']))
out('light_curves',[light('rh05820','KQ Cnc','pulsating'),light('rh05820','AB Cnc','eclipsing')])

# 6, 7 random tests
P=J('tb/show/pmr.json'); N=J('nw/show/pmr.json'); H=lambda R:[q['plate'] for q in J(f'{R}/fresh/sample.json')]
stars=[(1,p,abs(old[p]['err'])) for p in H('rnd')]+[(2,p,abs(P[p]['err'])) for p in H('tb')]+[(3,p,abs(N[p]['err'])) for p in H('nw') if N.get(p)]     # bm01114 has no star-motion date
def count(R,k):
    c=dict(right=0,wrong=0,none=0)
    for p in H(R): c[verdict(R,k,p)[0] if os.path.exists(f'{S}/{R}/show/{k}_{p}.json') else 'none']+=1
    return c
out('random_tests',dict(plates=O,stars=stars,locked=dict(first=dict(right=4,wrong=1,none=25),second=count('tb','tb'),third=count('nw','lt'),fourth=dict(right=9,wrong=0,none=21),fifth=dict(right=12,wrong=0,none=18)),      # fourth: pilot/review/nascore.py; fifth: pilot/moon/moscore.py
    afterwards=dict(first=count('rnd','lt'),second=count('tb','lt')),expected={R:{q['plate']:q.get('nfaint' if R=='rnd' else 'nexp') for q in J(f'{R}/fresh/sample.json')} for R in('rnd','tb','nw')}))
d=J('dens/density.json'); out('density',dict(M=d['M'],ast=d['ast'],var={k:v for k,v in d['var'].items()})); out('series',{k:dict(n=v['n'],area=v['area'],scale=v['scale'],lim=v['lim']) for k,v in J('dens/series.json').items()})

# 8 the clock error: one plate star by star, every plate, all together
HH=np.arange(-72,73)/6.; tru=Time(J('rnd/show/plates.json')['mf10584'][2].rstrip('Z')).jd; rows=[]
for k,g in(('ltp','p'),('lte','e')):
    z=np.load(f'{S}/rnd/show/{k}_mf10584.npz'); info=json.loads(str(z['info'])); j=(tru-float(z['tf0']))*144; i=int(np.floor(j)); w=j-i; LV=z['LV'][:,i-72:i+73]*(1-w)+z['LV'][:,i-71:i+74]*w
    for n,l in zip(info,LV): rows.append((g,n[0],n[1],r2(l-np.log(np.mean(np.exp(l))))))
j1=J('mfl/shift_all.json'); e1=J('eb/shift.json'); k=lambda q:dict(hours=r2(q['H']),L=r2(np.array(q['L'])/q['n'],4),n=q['n']); HS=np.arange(-11.9,11.95,.1); sh={}
for K in('rr','eb'):                # pulsating stars, then eclipsing binaries, summed plate by plate on one grid of shifts
    z=json.load(open(f'{W}/shift/{K}.json')); h=np.array(z['H'])
    for p,v in z['P'].items(): q=sh.setdefault(p,dict(group=v['g'],n=0,L=np.zeros(len(HS)))); q['n']+=v['n']; q['L']+=np.interp(HS,h,v['L'])
pl={}
for p,v in sh.items(): b=float(HS[int(np.argmax(v['L']))]); pl[p]=dict(group=v['group'],n=v['n'],best=round(b,2),lead=round(float(v['L'].max()-v['L'][abs(HS-b)>1.5].max()),2))
dates={p:round(v['jd'],4) for p,v in json.load(open(W+'/shift/plates_dated.json')).items()}
out('log_error',dict(plate='mf10584',hours=r2(HH,4),stars=rows,plates=pl,dates=dates,together=dict(others=k(j1['ax/a 1926']),mf_after=k(j1['mf after']),run_pulsating=k(j1['mf suspect']),run_eclipsing=k(e1['mf suspect'])),mf10523=dict(jd=J('tb/show/lt_mf10523.json')['logged'],hours=J('tb/show/lt_mf10523.json')['both']['minus_log']*24)))
