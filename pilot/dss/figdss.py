"""DSS-I experiment: (a) star-motion date minus header date by survey, (b) offset of matched asteroid trails from the header time. usage: figdss.py OUT.png FIT.json[,FIT2] HITS.json[,HITS2]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,re,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from dssshow import year
O=sys.argv[1]; R=[r for f in sys.argv[2].split(',') for r in json.load(open(bdpaths.root(f))) if 't' in r]; H=[o for f in sys.argv[3].split(',') for o in json.load(open(bdpaths.root(f)))]
plt.rcParams.update({'font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.edgecolor':'#999999','text.color':'#191919','xtick.color':'#666666','ytick.color':'#666666'})
f,(a,b)=plt.subplots(1,2,figsize=(8.2,3.5),gridspec_kw=dict(width_ratios=[1.05,1])); N={'POSSI-E':('POSS-I red, north','#f47230'),'S':('Southern plates','#257de0')}
for k,(l,c) in N.items():
    q=[r for r in R if (r['SURVEY']=='POSSI-E')==(k=='POSSI-E')]; x=np.array([year(r['DATE-OBS']) for r in q]); e=np.array([r['t'] for r in q])-x; g=np.isfinite(e); s=np.array([max(r['formal'],r['jack']) for r in q]); fl=(abs(e)>1)&(abs(e)>4*s)
    a.plot(x[g&~fl],e[g&~fl],'.',ms=3,color=c,alpha=.45,mew=0); a.plot(x[g&fl],e[g&fl],'o',ms=5,mfc='none',mec=c,mew=1.2); a.text(1948.6 if k=='POSSI-E' else 1992.6,4.55,f'{l}\n{g.sum()} images\nmedian error {np.median(abs(e[g])):.2f} yr',ha='left' if k=='POSSI-E' else 'right',va='top',color='#191919',fontsize=8)
a.axhline(0,color='#999999',lw=.7,zorder=0); a.set_ylim(-4.6,4.7); a.set_xlim(1948,1993); a.set_xlabel('Date in the header'); a.set_ylabel('Star-motion date minus header (yr)'); a.set_title('(a) Dates from star motions',loc='left',fontsize=9,fontweight='bold'); a.plot([],[],'o',ms=5,mfc='none',mec='#666666',mew=1.2,label='Off by more than 1 yr and 4σ'); a.legend(loc='lower right',frameon=False,fontsize=7.6,handletextpad=.2)
B=np.arange(-37,37.1,2); T={k:[x[0] for o in H if (o['survey']=='POSSI-E')==(k=='POSSI-E') for x in o['hits']] for k in N}; n={k:np.histogram(v,B)[0] for k,v in T.items()}; m=max(max(v) for v in n.values()); w=.85
for i,k in enumerate(N): b.bar(B[:-1]+1+(i-.5)*w,n[k],w,color=N[k][1],lw=0)
b.set_ylim(0,m*1.22); b.set_xlim(-37,37); b.set_xticks([-24,-12,0,12,24]); b.set_xlabel('Trail time minus header time (h)'); b.set_ylabel('Matched asteroid trails'); b.set_title('(b) Header times against asteroids',loc='left',fontsize=9,fontweight='bold'); b.text(24,m*1.19,'one day after\nthe header',ha='center',va='top',color='#444444',fontsize=7.8)
b.legend(handles=[plt.Rectangle((0,0),1,1,color=N[k][1],lw=0,label=N[k][0]) for k in N],loc='upper left',frameon=False,fontsize=7.8); f.tight_layout(w_pad=2.2); f.savefig(O,dpi=180); f.savefig(O[:-4]+'.pdf')
