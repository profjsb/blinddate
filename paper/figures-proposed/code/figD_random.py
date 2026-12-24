"""The random-plate tests. (a) what the chain reported; (b) error of every plate from star motions alone, and of the dates reported once asteroids and variables are added."""
from common import *; import json
def rows(R,k):
    o={}
    for q in json.load(open(f'{S}/{R}/fresh/sample.json')):
        p=q['plate']; b=json.load(open(f'{S}/{R}/show/{k}_{p}.json'))['both']; top=max(x[0] for c in('mirror','flip','rot') for x in json.load(open(f'{S}/{R}/show/{k}_{p}_{c}.json'))['null']); o[p]=b['minus_log'] if b['margin']>=4 and b['nmatch']>=1 and b['peak']>=top else None
    return o
ok=lambda p,e:abs(e-(SH if p=='mf10523' else 0))<=.5; SH=6.51/24
old=json.load(open(S+'/mf/wall_old.json')); new=json.load(open(S+'/tb/show/pmr.json')); e1=[abs(old[q['plate']]['err']) for q in json.load(open(S+'/rnd/fresh/sample.json'))]; e2=[abs(v['err']) for v in new.values()]; star=np.array(e1+e2)*365.25*1440
t2p,t2e,t1e=rows('tb','tb'),rows('tb','lt'),rows('rnd','lt'); cnt=lambda d:(sum(e is not None and ok(p,e) for p,e in d.items()),sum(e is not None and not ok(p,e) for p,e in d.items()),sum(e is None for e in d.values())); print('test 2 pulsating',cnt(t2p),'all clocks, limit',cnt(t2e),'| test 1 plates, all clocks',cnt(t1e),'| star median %.2f yr of %d'%(np.median(star)/365.25/1440,len(star)))
# test 1 as locked: asteroids only, margin 5
B=[('Test 1: asteroids only',(4,1,25),True),('Test 2: + pulsating stars',cnt(t2p),True),('Test 2 again: + eclipsing\nbinaries and brightness limit',cnt(t2e),False),('Test 3: all clocks,\n30 more new plates',None,True)]
f,(a,b)=plt.subplots(1,2,figsize=(7.2,2.9),gridspec_kw=dict(width_ratios=[1,1.12]))
for i,(t,c,lock) in enumerate(B):
    y=-i
    if c is None: a.barh(y,30,height=.56,fc='white',ec=AXIS,lw=.8,ls=(0,(3,2))); a.text(15,y,'being scored now',ha='center',va='center',fontsize=7,color='#444444'); continue
    x=0
    for n,k,ink in zip(c,(BLUE,ORANGE,'#dcdcdc'),('white','white','#444444')):
        if n: a.barh(y,n-.12,left=x+.06,height=.56,color=k,lw=0); a.text(x+n/2,y,str(n),ha='center',va='center',fontsize=7.6,color=ink,fontweight='bold') if n>1 else a.text(x+n/2,y+.36,str(n),ha='center',va='bottom',fontsize=7,color=INK); x+=n
a.set_yticks([-i for i in range(len(B))],[r[0] for r in B],fontsize=7.2); a.tick_params(axis='y',length=0,labelcolor=INK); a.set_xlim(0,30); a.set_xticks([0,10,20,30]); a.set_ylim(-3.5,.95); a.spines['left'].set_visible(False); a.set_xlabel('Plates (30 drawn at random in each test)'); a.set_title('(a) What the chain reported',x=-.62,pad=19); a.text(30.3,-2,'after\nthe fact',fontsize=6.4,va='center',color='#444444')
a.legend(handles=[plt.Rectangle((0,0),1,1,color=k,label=l) for k,l in((BLUE,'Right night'),(ORANGE,'Wrong'),('#dcdcdc','No answer'))],loc='lower left',bbox_to_anchor=(-.02,.985),ncol=3,fontsize=6.8,handlelength=.9,handletextpad=.4,columnspacing=1.)
rg=np.random.default_rng(4); b.plot(star,1+rg.uniform(-.2,.2,len(star)),'o',ms=4,color=BLUE,mec='white',mew=.4); fin=[(p,e) for d in(t1e,t2e) for p,e in d.items() if e is not None]; g=np.array([abs(e)*1440 for p,e in fin if ok(p,e) and p!='mf10523']); w=[abs(e)*1440 for p,e in fin if not ok(p,e)]; z=[abs(e)*1440 for p,e in fin if p=='mf10523']
b.plot(np.clip(g,.25,None),rg.uniform(-.2,.2,len(g)),'o',ms=4.4,color=TEAL,mec='white',mew=.4); b.plot(w,[0]*len(w),'X',ms=6,color=ORANGE,mec='white',mew=.5); b.plot(z,[0],'D',ms=5,mfc='white',mec=TEAL,mew=1.2)
for v,y in((np.median(star),1),(np.median(g),0)): b.plot([v,v],[y-.33,y+.33],color=INK,lw=1.6)
b.text(np.median(star),1.37,f'median {np.median(star)/365.25/1440:.1f} yr',ha='center',fontsize=7.4,fontweight='bold'); b.text(np.median(g),.37,f'median {np.median(g):.0f} min',ha='center',fontsize=7.4,fontweight='bold'); b.text(z[0],-.22,'the log is wrong\nby 6.5 h',ha='center',va='top',fontsize=6.4); b.text(w[0],-.22,'wrong\ndate',ha='center',va='top',fontsize=6.4)
D_=1440.; b.set_xscale('log'); b.set_xlim(.2,2e7); b.set_xticks([1,60,D_,30*D_,365.25*D_,3652.5*D_],['1 min','1 h','1 day','1 mon','1 yr','10 yr']); b.minorticks_off(); b.tick_params(axis='x',labelsize=7); b.set_ylim(-.72,1.62); b.set_yticks([1,0],['Star motions\nonly (60 plates)',f'All clocks\n({len(fin)} dates\nreported)'],fontsize=7.2); b.tick_params(axis='y',length=0,labelcolor=INK); b.spines['left'].set_visible(False); b.grid(axis='x',color='#eeeeee',lw=.7); b.set_axisbelow(True); b.set_xlabel('Difference from the logged time'); b.set_title('(b) From years to minutes',x=-.25,pad=19)
print('reported',len(fin),'right',len(g)+len(z),'median %.1f min, max %.1f'%(np.median(g),g.max()),'wrong %.1f yr'%(w[0]/D_/365.25)); f.tight_layout(w_pad=.8); save(f,'D_random_tests')
