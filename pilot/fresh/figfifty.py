import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import csv,sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S,O=bdpaths.root(sys.argv[1]),sys.argv[2]; f=lambda v:float(v) if v not in('',None) else np.nan
R=[[{k:(v if k in('plate','field','group') else f(v)) for k,v in r.items()} for r in csv.DictReader(open(f'{S}/fresh/{n}.csv'))] for n in('res50','res30')]
plt.rcParams.update({'font.family':'sans-serif','font.size':8,'axes.edgecolor':'#999999','text.color':'#191919','axes.labelcolor':'#191919','xtick.color':'#666666','ytick.color':'#666666','axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
B,OR,G='#257de0','#f47230','#8a8a8a'; F,a=plt.subplots(1,2,figsize=(7.4,3.35),sharey=True); F.subplots_adjust(left=.075,right=.99,bottom=.135,top=.90,wspace=.06); TOP=110; lo=.04
rg=np.random.default_rng(1)
for r in R[0]:
    y=abs(r['frozen_err']); x=r['scale']*np.exp(rg.normal(0,.025))
    if np.isfinite(y): a[0].plot(x,max(y,lo*1.1),'o',ms=5.5,mfc=B,mec='white',mew=.7)
    else: a[0].plot(x,TOP*np.exp(rg.normal(0,.12)),'x',ms=4.5,color=G,mew=1.2)
for x in(205,450): a[0].axvline(x,color='#bbbbbb',lw=.8,ls=(0,(3,2)))
for l,h,g in((50,205,'fine'),(205,450,'medium'),(450,1500,'patrol')):
    e=[abs(r['frozen_err']) for r in R[0] if r['group']==g]; m=np.nanmedian(e); 
    if g!='patrol': a[0].plot([l*1.03,h/1.03],[m,m],color='#191919',lw=1.3); 0
a[0].set_xscale('log'); a[0].set_xlim(50,1500); a[0].set_xticks([60,100,200,400,1000]); a[0].set_xticklabels(['60','100','200','400','1000']); a[0].minorticks_off(); a[0].set_xlabel('Plate scale (arcsec/mm)'); a[0].set_title('(a) Frozen model, first 50 plates',loc='left',fontsize=8.6)
for s,Q in enumerate(R):
    for r in Q:
        if r['group']!='fine': continue
        m='o' if s==0 else 'D'; z=5.5 if s==0 else 4.8; y,p=abs(r['frozen_err']),abs(r['pooled_err']); J=np.exp(rg.normal(0,.1)); yy=y if np.isfinite(y) else TOP*J; pp=p if np.isfinite(p) else TOP*J
        if r['tiles_pooled']==36: a[1].plot(r['lim'],max(yy,lo*1.1),m,ms=z,mfc=B,mec='white',mew=.7,zorder=4); continue
        a[1].plot([r['lim']]*2,[max(yy,lo*1.1),max(pp,lo*1.1)],color='#c9c9c9',lw=.9,zorder=1)
        a[1].plot(r['lim'],max(pp,lo*1.1),m if np.isfinite(p) else 'x',ms=z if np.isfinite(p) else 4.5,mfc=OR,mec='white' if np.isfinite(p) else G,mew=.7 if np.isfinite(p) else 1.2,zorder=3)
D=[abs(r['frozen_err']) for Q in R for r in Q if r['group']=='fine' and r['lim']>=15.5]; H=[abs(r['pooled_err']) for Q in R for r in Q if r['group']=='fine' and r['lim']<15.5]
for x0,x1,m in((15.5,18,np.median(D)),(12.9,15.45,np.nanmedian(H))): a[1].plot([x0,x1],[m,m],color='#191919',lw=1.3,zorder=6)
a[1].text(12.95,.05,f'Lines are medians: {np.nanmedian(H):.1f} yr shallow, {np.median(D):.2f} yr deep',fontsize=7); a[0].text(1450,.05,'Lines are medians: 0.8 yr fine, 2.1 yr medium',fontsize=7,ha='right')
a[1].set_xlim(12.8,18.1); a[1].set_xlabel('Limiting magnitude'); a[1].set_title('(b) Fine-scale plates (≤ 205″/mm), both samples',loc='left',fontsize=8.6)
for q in a: q.set_yscale('log'); q.set_ylim(lo,190); q.set_yticks([.1,1,10,TOP]); q.set_yticklabels(['0.1','1','10','no date']); q.minorticks_off(); q.grid(axis='y',color='#ececec',lw=.7); q.set_axisbelow(True)
a[0].set_ylabel('|Fitted − logged date| (years)')
L=lambda m,c,l,s=5.5:plt.Line2D([],[],marker=m,color='none',mfc=c,mec='white',ms=s,label=l)
a[1].legend(handles=[L('o',B,'20′ tiles, first sample'),L('D',B,'20′ tiles, second sample',4.8),L('o',OR,'pooled, first (post hoc)'),L('D',OR,'pooled, second (unseen)',4.8)],fontsize=6.6,frameon=False,loc='upper right',bbox_to_anchor=(1.0,.93),labelspacing=.3,handletextpad=.2)
F.savefig(O+'/fresh.pdf'); F.savefig(O+'/fresh.png',dpi=180)
d=np.array([r['frozen_err'] for Q in R for r in Q if r['group']=='fine' and r['lim']>=15.5]); s=np.array([r['frozen_sig'] for Q in R for r in Q if r['group']=='fine' and r['lim']>=15.5]); print('deep both frozen',len(d),np.median(abs(d)),np.sqrt((d**2).mean()),(abs(d)<1).sum(),np.mean(abs(d/s)<1),np.mean(abs(d/s)<2)); H=np.array(H); print('shallow pooled',len(H),np.isnan(H).sum(),np.nanmedian(H),(H<1).sum(),(H<3).sum())
