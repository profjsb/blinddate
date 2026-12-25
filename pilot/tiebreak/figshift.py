"""The mf clock error: (a) hour angle of mf plates at Arequipa from the logged UT, against date; (b) which clock shift the RR Lyrae stars prefer, before, inside and after the run. usage: figshift.py S OUT"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,csv,glob,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from astropy.time import Time
S,O=bdpaths.root(sys.argv[1]),sys.argv[2]; D={}
for f in glob.glob(S+'/*/exps/*.json')+glob.glob(S+'/web/e_*.json'):
    try: r=list(csv.DictReader(json.load(open(f))))
    except Exception: continue
    for x in r:
        if x['series'] in('mf','ax','a') and x['wcssource']=='imwcs' and x['solnum']=='0' and x['expdate'] and '1925'<=x['expdate'][:4]<='1928': D[x['series'],int(x['platenum'])]=(x['expdate'].rstrip('Z'),float(x['ra']))
K=list(D); t=Time([D[k][0] for k in K]).jd; ra=np.array([D[k][1] for k in K]); yr=2000+(t-2451545)/365.25; se=np.array([k[0] for k in K]); n=np.array([k[1] for k in K]); ha=(((280.46061837+360.98564736629*(t-2451545)-71.5-ra)/15+12)%24)-12
plt.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.edgecolor':'#999999','text.color':'#191919','xtick.color':'#666666','ytick.color':'#666666'})
f,(a,b)=plt.subplots(1,2,figsize=(7.2,2.9),gridspec_kw=dict(width_ratios=[1.15,1])); o=se!='mf'; a.plot(yr[o],ha[o],'.',ms=2.5,color='#b5b5b5',label='A and AX telescopes'); m=(se=='mf')&~((n>=10104)&(n<=11002)); a.plot(yr[m],ha[m],'o',ms=3,color='#257de0',mec='none',label='MF'); m=(se=='mf')&(n>=10104)&(n<=11002); a.plot(yr[m],ha[m],'s',ms=3,color='#f47230',mec='none',label='MF 10104–11002')
a.axhline(0,color='#cccccc',lw=.7,zorder=0); a.set_ylim(-12,12); a.set_yticks([-12,-6,0,6,12]); a.set_xlim(1925,1928.6); a.set_xticks([1925,1926,1927,1928]); a.set_ylabel('Hour angle at Arequipa (h),\nfrom the logged time'); a.set_title('(a) Where the telescope pointed',loc='left',fontsize=8.4); a.legend(fontsize=6.6,frameon=True,framealpha=.9,edgecolor='none',loc='upper left',ncol=1,handletextpad=.2,borderpad=.2); a.text(1927.95,-10.9,'at Bloemfontein',ha='center',fontsize=6.8,color='#444444')
J=json.load(open(S+'/mfl/shift_all.json')); 
for k,c,l,w in(('mf before','#8fbdf0','MF, before',1.4),('mf after','#257de0','MF, after',1.8),('ax/a 1926','#8a8a8a','A and AX, same months',1.8),('mf suspect','#f47230','MF 10104–11002',2.2)): q=J[k]; b.plot(q['H'],np.array(q['L'])/q['n'],color=c,lw=w,label=l)
q=json.load(open(S+'/eb/shift.json'))['mf suspect']; b.plot(q['H'],np.array(q['L'])/q['n'],color='#7a5cc9',lw=1.8,ls=(0,(5,1.5)),label='MF 10104–11002, eclipsing')
b.axvline(6.51,color='#191919',lw=.8,ls=(0,(4,2))); b.text(6.8,-4.7,'Arequipa minus\nBloemfontein',fontsize=6.8,va='top'); b.set_xlim(-12,12); b.set_xticks([-12,-6,0,6,12]); b.set_ylim(-7.6,0); b.set_xlabel('Shift added to the logged time (h)'); b.set_ylabel('ln L per measurement'); b.set_title('(b) What the variable stars say',loc='left',fontsize=8.4); b.legend(fontsize=6.6,frameon=True,framealpha=.9,edgecolor='none',loc='lower left',borderpad=.2)
f.tight_layout(w_pad=1.6); f.savefig(O+'/shift.pdf'); f.savefig(O+'/shift.png',dpi=180)
m=(se=='mf')&(n>=10104)&(n<=11002); print('in run',m.sum(),'median HA in run %.2f, MF before %.2f, a/ax %.2f, MF after %.2f'%(np.median(ha[m]),np.median(ha[(se=='mf')&(n<10104)]),np.median(ha[o&(yr<1927)]),np.median(ha[(se=='mf')&(n>11002)])),'last before',sorted(n[(se=='mf')&(n<10104)])[-3:],'first in',sorted(n[m])[:3],'last in',sorted(n[m])[-3:],'first after',sorted(n[(se=='mf')&(n>11002)])[:3])
