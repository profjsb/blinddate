import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S,O=bdpaths.root(sys.argv[1]),sys.argv[2]; d=json.load(open(S+'/dens/density.json')); M=np.array(d['M'])
plt.rcParams.update({'font.family':'sans-serif','font.size':8.5,'axes.edgecolor':'#999999','axes.labelcolor':'#191919','text.color':'#191919','xtick.color':'#666666','ytick.color':'#666666','axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
f,ax=plt.subplots(1,3,figsize=(7.4,3.2),sharey=True); f.subplots_adjust(left=.085,right=.985,bottom=.15,top=.86,wspace=.08)
seq=['#0b2f5c','#1a5096','#257de0','#6ba6ea','#a9cbf3']; pick=[0,2,4,5]; lab={0:'|β| < 5°',2:'10–15°',4:'20–30°',5:'30–45°'}
for c,i in zip(seq,pick):
    y=np.array(d['ast'][i]); g=y>1e-4; ax[0].plot(M[g],y[g],color=c,lw=2); ax[0].text(17.65,y[-1],lab[i],fontsize=7.5,va='center')
C={'Mira':'#f47230','RR Lyrae':'#00b894','Classical Cepheid':'#f2a600','δ Scuti':'#ee7fac','Eclipsing':'#8a8a8a'}
for a,k in((ax[1],'plane'),(ax[2],'halo')):
    L=[]
    for n,c in C.items(): y=np.array(d['var'][n][k]); a.plot(M,y,color=c,lw=2); L.append([np.log10(y[-1]),n.replace('Classical ','')])
    L.sort()
    for i in range(1,len(L)): L[i][0]=max(L[i][0],L[i-1][0]+.25)
    for y,n in L: a.text(17.65,10**y,n,fontsize=7.5,va='center')
for a,t in zip(ax,('(a) Asteroids near opposition,\nby ecliptic latitude','(b) Variables, |b| < 15°','(c) Variables, |b| > 15°')):
    a.set_yscale('log'); a.set_ylim(1e-4,12); a.set_xlim(10,19.9); a.set_xticks([10,12,14,16]); a.set_title(t,fontsize=8.5,loc='left'); a.grid(axis='y',color='#ececec',lw=.7); a.set_axisbelow(True); a.set_xlabel('Limiting magnitude')
ax[0].set_ylabel('Objects per square degree, brighter than limit'); f.savefig(O+'/density.pdf'); f.savefig(O+'/density.png',dpi=170)
