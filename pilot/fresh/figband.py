"""(a) scatter about the fitted response curve against trial wavelength for one plate of each filter; (b) fitted wavelength for the labelled plates."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S,O=bdpaths.root(sys.argv[1]),sys.argv[2]; C={o['plate']:o for n in('passband','passband_main') for o in json.load(open(f'{S}/bar/{n}.json')) if 'curve' in o}; LAM=np.arange(350,811,5.)
q=[r for r in csv.DictReader(open(bdpaths.PILOT+'/results/passband.csv')) if r['label']!='none']
plt.rcParams.update({'font.family':'sans-serif','font.size':7.6,'axes.edgecolor':'#999999','text.color':'#191919','axes.labelcolor':'#191919','xtick.color':'#666666','ytick.color':'#666666','axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
col=dict(blue='#257de0',yellow='#f2a600',red='#f47230'); nm=dict(blue='Blue',yellow='Yellow',red='Red'); f,(a,b)=plt.subplots(2,1,figsize=(3.5,4.3),height_ratios=[1.1,1])
for lab in('blue','yellow','red'):
    s=sorted((r for r in q if r['label']==lab),key=lambda r:float(r['lam_syn'])); m=np.median([float(r['lam_syn']) for r in s]); r=min((r for r in s if r['plate'] in C),key=lambda r:abs(float(r['lam_syn'])-m)); c=np.array(C[r['plate']]['curve']); y=c/c.min(); g=y<2.05
    a.plot(LAM[g],y[g],color=col[lab],lw=2); i=int(np.argmin(y)); a.plot(LAM[i],1,'o',ms=5.5,color=col[lab],mec='white',mew=1); a.text(LAM[i]+dict(blue=0,yellow=-14,red=16)[lab],.945,f"{nm[lab]}\n{r['plate']}",ha='center',va='top',fontsize=6.8); print(lab,r['plate'],r['lam_syn'],'min scatter',c.min())
a.set_ylim(.72,2.05); a.set_xlim(350,810); a.set_ylabel('Scatter / minimum scatter'); a.set_xlabel('Trial wavelength (nm)'); a.set_title('(a) Fit for one plate of each kind',loc='left',fontsize=8.2); a.grid(axis='y',color='#eeeeee'); a.set_axisbelow(True)
rg=np.random.default_rng(3)
for j,lab in enumerate(('red','yellow','blue')):
    s=[r for r in q if r['label']==lab]; v=np.array([float(r['lam_syn']) for r in s]); e=np.array([float(r['lam_syn_err']) for r in s]); y=j+rg.uniform(-.25,.25,len(s)); b.errorbar(v,y,xerr=e,fmt='none',ecolor='#cccccc',lw=.9,zorder=2); b.plot(v,y,'o',ms=4.5,color=col[lab],mec='white',mew=.6,zorder=3); b.text(805,j,f'{len(s)} plates\nmedian {np.median(v):.0f} nm',ha='right',va='center',fontsize=6.8)
b.set_yticks([0,1,2],['Red','Yellow','Blue']); b.set_ylim(-.5,2.5); b.set_xlim(350,810); b.grid(axis='x',color='#eeeeee'); b.set_axisbelow(True); b.set_xlabel('Fitted effective wavelength (nm)'); b.set_ylabel('Harvard record'); b.set_title('(b) All plates with a known filter',loc='left',fontsize=8.2)
f.tight_layout(h_pad=1.2); f.savefig(O+'/band.pdf'); f.savefig(O+'/band.png',dpi=190)
