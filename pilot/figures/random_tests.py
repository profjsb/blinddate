"""The random-plate tests. (a) what the chain reported; (b) error of every plate from star motions alone, and of the dates reported once asteroids and variables are added."""
from common import *
D=load('random_tests'); t3=lambda c:(c['right'],c['wrong'],c['none']); f,(a,b)=plt.subplots(1,2,figsize=(7.2,3.6),gridspec_kw=dict(width_ratios=[1,1.12]))
B=[('Test 1: asteroids only',t3(D['locked']['first']),''),('Test 2: + pulsating stars',t3(D['locked']['second']),''),('Test 2 again: + eclipsing\nbinaries and brightness limit',t3(D['afterwards']['second']),'after\nthe fact'),('Test 3: the full method',t3(D['locked']['third']),''),('Test 4: the full method, no\nasteroids required',t3(D['locked']['fourth']),''),('Test 5: the full method',t3(D['locked']['fifth']),'')]
for i,(t,c,note) in enumerate(B):
    x=0
    for n,k,ink in zip(c,(BLUE,ORANGE,NONE),('white','white','#444444')):
        if n: a.barh(-i,n-.12,left=x+.06,height=.56,color=k,lw=0,alpha=.55 if note and k==BLUE else 1); a.text(x+n/2,-i,str(n),ha='center',va='center',fontsize=7.6,color=ink,fontweight='bold') if n>1 else a.text(x+n/2,-i+.36,str(n),ha='center',va='bottom',fontsize=7); x+=n
    a.text(30.4,-i,note,fontsize=6.4,va='center',color='#444444')
a.set_yticks([-i for i in range(len(B))],[r[0] for r in B],fontsize=7.2); a.tick_params(axis='y',length=0,labelcolor=INK); a.set_xlim(0,30); a.set_xticks([0,10,20,30]); a.set_ylim(-5.5,.95); a.spines['left'].set_visible(False); a.set_xlabel('Plates (30 drawn at random in each test)'); a.set_title('(a) What the chain reported',x=-.62,pad=19)
a.legend(handles=[plt.Rectangle((0,0),1,1,color=k,label=l) for k,l in((BLUE,'Right night'),(ORANGE,'Wrong'),(NONE,'Inconclusive'))],loc='lower left',bbox_to_anchor=(-.02,.985),ncol=3,fontsize=6.8,handlelength=.9,handletextpad=.4,columnspacing=1.)
DAY=1440.; YR=365.25*DAY; rg=np.random.default_rng(4); star=np.array([s[2] for s in D['stars']])*YR; H=6.51*60
def dates(T): return [(p['plate'],p['outcome'],abs(p['minus_log'])*DAY) for p in D['plates'] if p['test'] in T and p['outcome']!='none']
b.plot(star,2+rg.uniform(-.2,.2,len(star)),'o',ms=3.8,color=BLUE,mec='white',mew=.4); early,last=dates((1,2)),dates((3,)); med=[]
for y,L in((1,early),(0,last)):
    g=np.array([e for p,o,e in L if o=='right' and p!='mf10523']); b.plot(np.clip(g,.25,None),y+rg.uniform(-.2,.2,len(g)),'o',ms=4.2,color=TEAL,mec='white',mew=.4); med.append((np.median(g),y)); print('dates',len(L),'right',sum(o=='right' for _,o,_ in L),'median %.1f min, max %.1f'%(np.median(g),g.max()))
    for p,o,e in L:
        if o=='wrong': b.plot(e,y,'X',ms=6,color=ORANGE,mec='white',mew=.5); b.text(e,y-.24,'wrong\ndate',ha='center',va='top',fontsize=6.4); print(p,'wrong by %.1f yr'%(e/YR))
        if p=='mf10523': b.plot(e,y,'D',ms=5,mfc='white',mec=TEAL,mew=1.2); b.text(e,y-.24,'the log is wrong\nby 6.5 h',ha='center',va='top',fontsize=6.4)
med.append((np.median(star),2)); print('star motions',len(star),'median %.2f yr'%(np.median(star)/YR))
for v,y in med: b.plot([v,v],[y-.33,y+.33],color=INK,lw=1.6); b.text(v,y+.37,f'median {v/YR:.1f} yr' if y==2 else f'{v:.0f} min',ha='center',fontsize=7.4,fontweight='bold')
b.set_xscale('log'); b.set_xlim(.2,2e7); b.set_xticks([1,60,DAY,30*DAY,YR,10*YR],['1 min','1 h','1 day','1 mon','1 yr','10 yr']); b.minorticks_off(); b.tick_params(axis='x',labelsize=7); b.set_ylim(-.5,2.72); b.set_yticks([2,1,0],[f'Star motions only\n({len(star)} plates)',f'All clocks, tests 1\nand 2 ({len(early)} dates)',f'All clocks, test 3\n({len(last)} dates)'],fontsize=7.2); b.tick_params(axis='y',length=0,labelcolor=INK); b.spines['left'].set_visible(False); b.grid(axis='x',color='#eeeeee',lw=.7); b.set_axisbelow(True); b.set_xlabel('Difference from the logged time'); b.set_title('(b) From years to minutes',x=-.29,pad=19)
f.tight_layout(w_pad=.8); save(f,'random_tests')
