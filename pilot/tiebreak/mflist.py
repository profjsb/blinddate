"""List of 1926 MF plates logged with the wrong longitude: logged and corrected mid-exposure, and the evidence for each. usage: mflist.py records.json shift.json outdir
Evidence: S DASCH lists Bloemfontein, and the logged start is a whole minute of sidereal time there; s only the listed site; J a Julian date written on the paper jacket gives the corrected time; C no gap over 9 d separates the plate from individually confirmed ones;
E, e as V, v but eclipsing binaries; V three or more RR Lyrae or delta Scuti stars prefer the shift by more than 2 in lnL; v the same from one or two stars; A asteroids give the corrected time.
Notes from the paper jackets: x the glass was exposed again the next evening (DASCH's position is that of the second exposure); d DASCH lists a second exposure (Sep 14) that is not on the jacket, so no corrected time is given; c after the gap of November 1926, when the telescope may have been at Chuquicamata, which would make the time 10.4 min earlier."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,csv,collections,numpy as np
from astropy.time import Time
from astropy.coordinates import get_sun
R,SH,O=map(bdpaths.root,sys.argv[1:4]); D=json.load(open(R)); V=json.load(open(SH))['mf suspect']['all']; AST={'mf10523'}; JAC={'mf10536','mf10587','mf10609','mf10775','mf10776','mf10778','mf10815'}; EB=json.load(open(bdpaths.DATA+'/eb/shift.json'))['mf suspect']['plates']; NOTE=dict(mf10734='x',mf10735='x',mf10737='x',mf10848='d',**{'mf%d'%n:'c' for n in range(10993,11003)})
LA,BL=(-71.55,-16.375),(26.4042,-29.0383); DG=(BL[0]-LA[0])/15; K=sorted(D,key=lambda p:int(p[2:]))
def st(jd): return (280.46061837+360.98564736629*(np.asarray(jd)-2451545.))%360
def alt(jd,ra,de,s): h=np.radians((st(jd)+s[0]-ra)%360); a,b=np.radians(s[1]),np.radians(de); return np.degrees(np.arcsin(np.sin(a)*np.sin(b)+np.cos(a)*np.cos(b)*np.cos(h)))
def ok(jd,ra,de,s): q=get_sun(Time(jd,format='jd')); return (alt(jd,q.ra.deg,q.dec.deg,s)<-6)&(alt(jd,ra,de,s)>5)
rows=[]
for p in K:
    d=D[p]
    if d['status']!=200: continue
    E={}
    for e in (d['catalog'] or []): E[e.get('exposure_num')]=[e.get('datetime'),e.get('exposure_length'),e.get('ctr_ra'),e.get('ctr_dec'),False]
    for e in (d['exposures'] or []):
        n=e.get('exposure_num')
        n=next((k for k,c in E.items() if c[0]==e.get('datetime')),n)      # on plates with several exposures the solved list repeats one number: go by the time
        if e.get('solution_num') in(0,None) and e.get('datetime'): E[n]=[e['datetime'],e.get('exposure'),e.get('ctr_ra'),e.get('ctr_dec'),True]
    if not E: rows.append([p,None,d['location'].get('name'),None,None,None,None,False]); continue
    for n,(t,x,ra,de,s) in sorted(E.items(),key=lambda o:o[0] or 0): rows.append([p,n,d['location'].get('name'),t,x,ra,de,s])
json.dump(rows,open(O+'/rows.json','w')); num=lambda r:int(r[0][2:])
T=[r for r in rows if r[3]]; jd=Time([r[3].rstrip('Z') for r in T]).jd; site=np.array([str(r[2]) for r in T]); N=np.array([num(r) for r in T]); x=np.array([r[4] if r[4] is not None else np.nan for r in T],float)
# in which clock are the logged times whole minutes?
def off(v): f=(v%1); return np.minimum(f,1-f)
for name,sel in(('Arequipa before',(site=='Arequipa')&(N<10134)),('run',(N>=10134)&(N<=11001)),('Bloemfontein after',N>11001)):
    if not sel.any(): continue
    for lab,lon in(('Bloemfontein',BL[0]),('Arequipa',LA[0])):
        for w,half in(('middle',0),('start',.5)):
            j=jd[sel]-half*x[sel]/1440; m=(st(j)+lon)/15*60; u=(j+.5)*1440; print('%-19s n %4d  %s %s: sidereal whole minutes %.0f%%, UT %.0f%%, local mean time %.0f%%'%(name,sel.sum(),lab,w,100*np.nanmean(off(m)<.05),100*np.nanmean(off(u)<.05),100*np.nanmean(off(u+lon*4)<.05)))
runs=[]
for r in rows:
    if not runs or runs[-1][0]!=r[2]: runs.append([r[2],r[0],r[0],set(),r[3],r[3]])
    q=runs[-1]; q[2]=r[0]; q[3].add(r[0]); q[4]=q[4] or r[3]; q[5]=r[3] or q[5]
print('\nlisted site, first, last, plates, first and last time'); [print(q[0],q[1],q[2],len(q[3]),str(q[4])[:16],str(q[5])[:16]) for q in runs[:40]]

SHIFT=(BL[0]-LA[0])/15/1.00273791/24; run=[(r,j) for r,j in zip(T,jd) if 10104<=num(r)<=11002]; out=[]; bad=[]; chk=collections.Counter()
conf={p for p,q in V.items() if q[0]>2 and q[1]>=3}|{p for p,q in EB.items() if q[0]>2 and q[1]>=3}|AST; tt=np.sort([q for _,q in run]); seg=np.r_[0,np.cumsum(np.diff(tt)>9)]; good={seg[np.searchsorted(tt,q)] for z,q in run if z[0] in conf}; CH={q:bool(seg[np.searchsorted(tt,q)] in good) for _,q in run}
print('stretches split by gaps over 9 d:',seg.max()+1,'with a confirmed plate',len(good),'| confirmed plates',len(conf))
for r,j in run:
    p,n,si,t,x_,ra,de,sol=r; c=j+SHIFT; m=(st(j-(x_ or 0)/2880)+BL[0])/15*60; T_=x_ is not None and min(m%1,1-m%1)<.05; assert si=='Bloemfontein'
    e='S' if T_ else 's'; e+='C' if CH[j] else ''; v=V.get(p)
    if v and v[0]>2: e+='V' if v[1]>=3 else 'v'
    b=EB.get(p)
    if b and b[0]>2: e+='E' if b[1]>=3 else 'e'
    if p in AST: e+='A'
    if p in JAC: e+='J'
    o=bool(ok(c,ra,de,LA)) if ra is not None else None; chk[o]+=1; chk['logged possible at Arequipa',bool(ok(j,ra,de,LA)) if ra is not None else None]+=1
    if p=='mf10848' and n==1: c=None
    if o is False: bad.append((p,n,NOTE.get(p)))
    out.append(dict(plate=p,exposure=n,n_exp=0,logged_mid_ut=t.rstrip('Z')[:19],corrected_mid_ut=Time(c,format='jd').isot[:19] if c else '',exptime_min=x_,ra=ra,dec=de,solved=sol,evidence=e,note='' if p=='mf10848' and n==0 else NOTE.get(p,''),n_variables=v[1] if v else 0,dlnL_shift=round(v[0],1) if v else '',n_eclipsing=b[1] if b else 0,dlnL_shift_eclipsing=round(b[0],1) if b else '',night_and_up_at_arequipa_corrected=o))
cnt=collections.Counter(o['plate'] for o in out)
for o in out: o['n_exp']=cnt[o['plate']]
w=csv.DictWriter(open(O+'/mf1926_corrected_times.csv','w'),fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
print('\nplates',len(cnt),'exposures',len(out),'with several',sum(c>1 for c in cnt.values()),'unsolved exposures',sum(not o['solved'] for o in out)); print('evidence by exposure',collections.Counter(o['evidence'] for o in out)); pe={o['plate']:o['evidence'] for o in out}; print('by plate',collections.Counter(pe.values()))
print('possible at Arequipa at the corrected time',dict(chk)); print('not possible:',bad[:20])
ind=lambda q:any(c in q for c in 'VEAJ'); wk=lambda q:not ind(q) and any(c in q for c in 've'); print('individually confirmed',sum(ind(q) for q in pe.values()),'V and E both',sum('V' in q and 'E' in q for q in pe.values()),'E',sum('E' in q for q in pe.values()),'V',sum('V' in q for q in pe.values()),'weak only',sum(wk(q) for q in pe.values()),'series or site only',sum(not ind(q) and not wk(q) for q in pe.values()),'of which no C',[p for p,q in pe.items() if not ind(q) and not wk(q) and 'C' not in q],'| confirmed among last ten',[(p,q) for p,q in pe.items() if int(p[2:])>10992]); print('eclipsing undecided or against',[(p,q) for p,q in EB.items() if q[0]<=2]); cd=[o['logged_mid_ut'] for o in out if ind(o['evidence'])]; print('first and last confirmed',min(cd),max(cd)); cj=np.sort(Time(cd).jd); print('longest gap between confirmed plates %.1f d'%np.diff(cj).max())
print('tested but undecided',[(p,q[:2]) for p,q in V.items() if q[0]<=2]); print(out[0],out[-1])

from datetime import datetime,timedelta
def hm(t):
    if not t: return '---'
    q=datetime.fromisoformat(t)+timedelta(seconds=30); return q.strftime('%m-%d %H:%M')
cell=[]
for o in out: cell.append('%s%s%s & %s & %s & %s'%(o['plate'][2:],'/%d'%(int(o['exposure'])+1) if o['n_exp']>1 else '',{'x':'$^a$','d':'$^b$','c':'$^c$','':''}[o['note']],hm(o['logged_mid_ut']),hm(o['corrected_mid_ut']),' '.join(o['evidence'])))
NR,B=55,2; F=50*B; pg=[cell[:F]]+[cell[i:i+NR*B] for i in range(F,len(cell),NR*B)]; L=[]
for k,c in enumerate(pg):
    n=min(NR,-(-len(c)//B)); L.append('\\begin{table*}[p]\\centering\\footnotesize\\renewcommand{\\arraystretch}{0.93}\\setlength{\\tabcolsep}{6pt}'); L.append('\\caption{MF plates with corrected times (1926)\\label{tab:mf}}' if k==0 else '{\\normalsize\\textbf{Table \\ref{tab:mf}} \\emph{(continued)}}\\\\[4pt]')
    L.append('\\begin{tabular}{lccl@{\\hskip 30pt}lccl}\\hline\\hline'); L.append(' & '.join(['MF & Logged UT & Corrected UT & Evidence']*B)+'\\\\ \\hline')
    for i in range(n): L.append(' & '.join(c[i+n*b] if i+n*b<len(c) else ' & & & ' for b in range(B))+'\\\\'+('[2.5pt]' if i%5==4 and i<n-1 else ''))
    L.append('\\hline\\end{tabular}'); 
    if k==0: L.append('\\par\\smallskip\\begin{minipage}{0.93\\textwidth}\\footnotesize Times are month-day and hour:minute of mid-exposure. Evidence codes are defined in Appendix~\\ref{app:mf}. A number after a slash counts exposures on one plate. $^a$~The jacket notes a second exposure the next evening on the same glass; the time is for the first. $^b$~DASCH gives September 14 and the jacket September 16, so we give no corrected time.\\end{minipage}')
    L.append('\\end{table*}')
open(O+'/mftable.tex','w').write('\n'.join(L)+'\n'); print('table pages',len(pg),'rows',len(cell))
