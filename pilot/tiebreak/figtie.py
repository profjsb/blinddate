"""Tie-breaker test: lead of the logged night over every other date, asteroids alone and with variables. usage: figtie.py R OUT"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R,O=bdpaths.root(sys.argv[1]),sys.argv[2]; D=json.load(open(R+'/show/lead_eb.json')); OLD={o['p']:o for o in json.load(open(R+'/show/lead.json'))}; D.sort(key=lambda o:(o['nv'],o['b'] if o['b'] is not None else -99)); cl=lambda v:np.nan if v is None else max(v,-14)
plt.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'pdf.fonttype':42,'axes.edgecolor':'#999999','text.color':'#191919','xtick.color':'#666666','ytick.color':'#444444'})
f,ax=plt.subplots(figsize=(3.45,5.3)); ax.axvspan(4,46,color='#257de0',alpha=.07,lw=0); ax.axvline(0,color='#999999',lw=.8); ax.axvline(4,color='#257de0',lw=.8,ls=(0,(4,2)))
for i,o in enumerate(D):
    a,b=cl(o['a']),cl(o['b']); c_=cl(OLD[o['p']]['b']); ax.plot([np.nanmin([a,b,c_]),np.nanmax([a,b,c_])],[i,i],color='#c4c4c4',lw=1.6,zorder=1,solid_capstyle='round'); ax.plot(a,i,'o',ms=4.6,mfc='white',mec='#00916e',mew=1.2,zorder=2)
    ax.plot(c_,i,'o',ms=3.6,color='#f47230',zorder=2.5)
    ax.plot(b,i,'o',ms=5.4,mfc='#257de0' if o['lb'] else '#9a9a9a',mec='white',mew=.6,zorder=3)
ax.set_yticks(range(len(D))); ax.set_yticklabels([f"{o['p']}  {OLD[o['p']]['nv']:2d}+{o['nv']-OLD[o['p']]['nv']:<2d}" for o in D],fontsize=6.2,family='DejaVu Sans Mono'); ax.tick_params(axis='y',length=0); ax.set_ylim(-.8,len(D)+.1); ax.set_xlim(-15,45); ax.set_xticks([-10,0,10,20,30,40])
ax.set_xlabel('Lead of the logged night (ln L)'); ax.text(-15.6,len(D)-.1,'puls.+ecl.',ha='right',va='bottom',fontsize=6.2,color='#444444')
H=[plt.Line2D([],[],ls='',marker='o',ms=4.6,mfc='white',mec='#00916e',mew=1.2,label='Asteroids alone'),plt.Line2D([],[],ls='',marker='o',ms=3.6,color='#f47230',label='+ pulsating stars'),plt.Line2D([],[],ls='',marker='o',ms=5.4,mfc='#257de0',mec='white',label='+ pulsating and eclipsing, date reported'),plt.Line2D([],[],ls='',marker='o',ms=5.4,mfc='#9a9a9a',mec='white',label='+ pulsating and eclipsing, inconclusive')]
ax.legend(handles=H,fontsize=6.6,loc='lower left',bbox_to_anchor=(-.02,1.03),frameon=False,borderpad=0,handletextpad=.2,labelspacing=.3); f.tight_layout(); f.savefig(O+'/tie.pdf'); f.savefig(O+'/tie.png',dpi=200)
