"""Star motions against the log. (a) fitted against logged date for Barron's 46 plates and all 80 unseen plates, with the shuffled-motion control; (b) share of plates within a given error."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../../pilot')); import bdpaths
from common import *; import json,csv; from astropy.time import Time
yr=lambda d:Time(d.rstrip('Z')).decimalyear; J=lambda f:json.load(open(f'{S}/{f}'))
old=J('mf/wall_old.json'); ex={r['series']+r['platenum'].zfill(5):r['expdate'] for r in csv.DictReader(json.load(open(S+'/web/exps_m44.json'))) if r['expdate']}
B=list(csv.DictReader(open(bdpaths.PILOT+'/results/barron_comparison.csv'))); G={'m44':[(yr(ex[r['plate']]),old[r['plate']]['err']) for r in B],'fine':[],'rest':[]}; barron=np.array([abs(float(r['barron'])) for r in B])
for f,s in(('mf/wall_new.json','mf/fresh/sample.json'),('w2/wall.json','w2/fresh/sample.json')):
    Q={q['plate']:q for q in J(s)}
    for p,v in J(f).items(): G['fine' if v['group']=='Fine deep' else 'rest'].append((yr(Q[p]['date']),v['err']))
G={k:np.array(v) for k,v in G.items()}; Q={q['plate']:q for q in J('mf/fresh/sample.json')}
null=np.array([(yr(Q[p]['date']),v['err']) for p,v in J('mf/wall_new_null.json').items()]+[(v['log'],v['t']-v['log']) for v in J('bar/rerun_null.json').values()])
f,(a,b)=plt.subplots(1,2,figsize=(7.1,3.0),gridspec_kw=dict(width_ratios=[1,1.0])); col={'m44':BLUE,'fine':TEAL,'rest':ORANGE}; lab={'m44':'Barron et al. plates (46)','fine':'New, fine and deep (16)','rest':'New, coarser or shallower (64)'}
a.plot([1885,1985],[1885,1985],color=AXIS,lw=.8,zorder=1); a.plot(null[:,0],null.sum(1),'o',ms=3.8,mfc='white',mec=GRAY,mew=.8,zorder=2)
for k in('m44','rest','fine'): a.plot(G[k][:,0],G[k].sum(1),'o',ms=4.4,color=col[k],mec='white',mew=.5,zorder=3)
a.set_xlim(1885,1985); a.set_ylim(1885,2052); a.set_xticks([1900,1920,1940,1960,1980]); a.set_yticks([1900,1940,1980,2020]); a.set_xlabel('Logged date'); a.set_ylabel('Date from star motions'); a.set_title('(a) Fitted against logged date')
a.text(1887,2047,'Control: star motions shuffled among stars (94).\nNo date left, so every plate lands near 2017',fontsize=6.8,va='top',linespacing=1.25)
h=[plt.Line2D([],[],ls='',marker='o',ms=4.6,color=col[k],mec='white',mew=.5,label=lab[k]) for k in('m44','fine','rest')]; a.legend(handles=h,loc='upper left',bbox_to_anchor=(-.02,.72),handletextpad=.1,labelspacing=.35,fontsize=6.8)
R=[(barron,GRAY,'Barron et al. (2008),\ntheir 46 plates'),(abs(G['m44'][:,1]),BLUE,'This work,\nthe same 46 plates'),(abs(G['fine'][:,1]),TEAL,'This work, 16 new plates,\nfine and deep'),(abs(G['rest'][:,1]),ORANGE,'This work, 64 new plates,\ncoarser or shallower'),(abs(null[:,1]),'#c4c4c4','Control,\nmotions shuffled')]; rg=np.random.default_rng(2)
for i,(e,c,t) in enumerate(R):
    y=-i; m=np.median(e); b.plot(np.clip(e,.012,None),y+rg.uniform(-.23,.23,len(e)),'o',ms=3.6,color=c,mec='white',mew=.4,alpha=.95); b.plot([m,m],[y-.36,y+.36],color=INK,lw=1.6); b.text(1.02,y,f'{m:.0f} yr' if m>9 else f'{m:.1f} yr' if m>1 else f'{m:.2f} yr',transform=b.get_yaxis_transform(),ha='left',va='center',fontsize=7.6,fontweight='bold'); print(t.replace('\n',' '),len(e),'median %.2f  within 1 yr %d  range %.2f-%.1f'%(m,(e<1).sum(),e.min(),e.max()))
b.set_xscale('log'); b.set_xlim(.01,250); b.set_ylim(-4.6,.8); b.set_xticks([.01,.1,1,10,100],['0.01','0.1','1','10','100']); b.minorticks_off(); b.set_yticks([-i for i in range(len(R))],[r[2] for r in R],fontsize=7); b.tick_params(axis='y',length=0,labelcolor=INK); b.spines['left'].set_visible(False); b.grid(axis='x',color='#eeeeee',lw=.7); b.set_axisbelow(True); b.set_xlabel('Error in the date (yr)'); b.set_title('(b) Error of each plate'); b.text(1.02,.62,'median',transform=b.get_yaxis_transform(),ha='left',va='center',fontsize=7,color=TICK)
f.tight_layout(w_pad=1.2); save(f,'A_star_motions')
