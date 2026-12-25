"""Third random test: lead of the logged night over every other date, asteroids alone, with pulsating stars, and with the full method. usage: fignew.py R OUT"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,os,sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R,O=bdpaths.root(sys.argv[1]),sys.argv[2]; Q=json.load(open(R+'/fresh/sample.json')); C3=('mirror','flip','rot'); D=[]
def lead(d): return d['margin'] if d.get('rank_log',-9)==0 else max(d['best_that_night']-d['peak'],-14) if 'best_that_night' in d else -14
for q in Q:
    p=q['plate']
    if not os.path.exists(f'{R}/show/lt_{p}.json'): continue
    d=json.load(open(f'{R}/show/lt_{p}.json')); e=json.load(open(f'{R}/show/lp_{p}.json')); top=max(x[0] for c in C3 for x in json.load(open(f'{R}/show/lt_{p}_{c}.json'))['null']); b=d['both']
    D.append(dict(p=p,a=lead(d['ast_only']),c=lead(e['both']),b=lead(b),n=(d['npul'],d['neb']),lb=b['margin']>=4 and b['nmatch']>=1 and b['peak']>=top,nm=b['nmatch']))
D.sort(key=lambda o:(sum(o['n']),o['b'])); plt.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'pdf.fonttype':42,'axes.edgecolor':'#999999','text.color':'#191919','xtick.color':'#666666','ytick.color':'#444444'})
f,ax=plt.subplots(figsize=(3.45,5.2)); ax.axvspan(4,60,color='#257de0',alpha=.07,lw=0); ax.axvline(0,color='#999999',lw=.8); ax.axvline(4,color='#257de0',lw=.8,ls=(0,(4,2)))
for i,o in enumerate(D):
    v=[o['a'],o['b'],o['c']]; ax.plot([min(v),max(v)],[i,i],color='#c4c4c4',lw=1.6,zorder=1,solid_capstyle='round'); ax.plot(o['a'],i,'o',ms=4.6,mfc='white',mec='#00916e',mew=1.2,zorder=2); ax.plot(o['b'],i,'o',ms=5.4,mfc='#257de0' if o['lb'] else '#9a9a9a',mec='white',mew=.6,zorder=3); ax.plot(o['c'],i,'o',ms=2.8,color='#f47230',zorder=4)
ax.set_yticks(range(len(D))); ax.set_yticklabels([f"{o['p']}  {o['n'][0]:2d}+{o['n'][1]:<2d}" for o in D],fontsize=6.2,family='DejaVu Sans Mono'); ax.tick_params(axis='y',length=0); ax.set_ylim(-.8,len(D)+.1); ax.set_xlim(-15,60); ax.set_xticks([-10,0,10,20,30,40,50]); ax.set_xlabel('Lead of the logged night (ln L)'); ax.text(-15.6,len(D)-.1,'puls.+ecl.',ha='right',va='bottom',fontsize=6.2,color='#444444')
L=lambda **k:plt.Line2D([],[],ls='',marker='o',**k)
ax.legend(handles=[L(ms=4.6,mfc='white',mec='#00916e',mew=1.2,label='Asteroids alone'),L(ms=2.8,color='#f47230',label='+ pulsating stars'),L(ms=5.4,mfc='#257de0',mec='white',label='+ eclipsing binaries: right night reported'),L(ms=5.4,mfc='#9a9a9a',mec='white',label='+ eclipsing binaries: inconclusive')],fontsize=6.6,loc='lower left',bbox_to_anchor=(-.02,1.03),frameon=False,borderpad=0,handletextpad=.2,labelspacing=.3)
f.tight_layout(); f.savefig(O+'/full.pdf'); f.savefig(O+'/full.png',dpi=200); print([(o['p'],round(o['a'],1),round(o['c'],1),round(o['b'],1),o['nm'],o['lb']) for o in D]); print('largest change from adding binaries',max(abs(o['b']-o['c']) for o in D),'raised',sum(o['b']>o['c']+.05 for o in D),'lowered',sum(o['b']<o['c']-.05 for o in D),'mean where both lead',np.mean([o['b']-o['c'] for o in D if o['b']>0 and o['c']>0]))
