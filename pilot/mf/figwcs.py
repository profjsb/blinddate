"""Paper figure: what sets the star-motion error. (a) date error of the WCS refit against plate scale; (b) scatter of star positions against plate scale."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,numpy as np,os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S=bdpaths.DATA; O=sys.argv[1]; plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#888','xtick.color':'#444','ytick.color':'#444'})
B,Or,G='#257de0','#f47230','#777'; L=[]
for k in('old','new'):
    for p,r in json.load(open(f'{S}/mf/wall_{k}.json')).items():
        if 'err' in r and r['group'] not in('barron','medium','patrol') and r['lim']>=15.5 and r['scale']<=205: L.append((p,r['scale'],abs(r['err']),r['sig'],0))
if os.path.exists(S+'/w2/wall.json'):
    for p,r in json.load(open(S+'/w2/wall.json')).items():
        if 'err' in r and r['lim']>=15.5: L.append((p,r['scale'],abs(r['err']),r['sig'],1))
x=np.array([l[1] for l in L],float); e=np.array([l[2] for l in L]); s=np.array([l[3] for l in L]); mf=np.array([l[0][:2]=='mf' for l in L]); new=np.array([l[4] for l in L])==1; j=x*np.exp(np.random.default_rng(3).normal(0,.018,len(x)))
fig,ax=plt.subplots(1,2,figsize=(7.1,2.75),constrained_layout=True)
for a,y in zip(ax,(np.clip(e,.02,None),s)):
    for q,c,m,lab in((~mf&~new,B,'o','Other telescopes'),(~mf&new,B,'D','Other, second test'),(mf,Or,'s','MF')):
        if q.any(): a.plot(j[q],y[q],m,ms=4.3,color=c,mec='white',mew=.6,label=f'{lab} ({q.sum()})')
    a.set_xscale('log'); a.set_yscale('log'); a.set_xticks([60,100,170]); a.set_xticklabels(['60','100','170']); a.minorticks_off(); a.set_xlabel('Plate scale (arcsec/mm)'); a.grid(axis='y',color='#eee',lw=.6); a.set_axisbelow(True); a.set_xlim(52,235)
ax[0].set_yticks([.03,.1,.3,1,3]); ax[0].set_yticklabels(['0.03','0.1','0.3','1','3']); ax[0].set_ylabel('|Star-motion date - logged| (yr)'); ax[0].set_title('(a) Date error, deep plates',loc='left',fontsize=8.5)
for lo,hi in((52,110),(110,235)):
    q=(x>lo)&(x<=hi); m=np.median(e[q]); ax[0].plot([lo*1.04,hi/1.04],[m,m],color='#222',lw=1.1); ax[0].text(lo*1.05,m*1.12,f'median\n{m:.2f} yr' if lo>100 else f'median {m:.2f} yr',fontsize=7,color='#222',bbox=dict(fc='white',ec='none',pad=.5,alpha=.8))
k=np.median(s/x)*1000; t=np.array([54,225]); ax[1].plot(t,t*k/1000,color='#222',lw=1); ax[1].text(54,.6,f'{k:.1f} µm on the plate',fontsize=7,color='#222'); ax[1].set_yticks([.2,.5,1]); ax[1].set_yticklabels(['0.2','0.5','1']); ax[1].set_ylabel('Scatter of star positions (arcsec)'); ax[1].set_title('(b) Position scatter',loc='left',fontsize=8.5); ax[1].legend(frameon=False,fontsize=7,loc='lower right',handletextpad=.2)
for f in('pdf','png'): fig.savefig(f'{O}/scale.{f}',dpi=200)
print(len(L),'k',k,'medians',[round(float(np.median(e[(x>a)&(x<=b)])),2) for a,b in((0,110),(110,300))])
