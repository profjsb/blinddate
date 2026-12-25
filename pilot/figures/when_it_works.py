"""When does it work? (a) outcome of the random plates against the number of known asteroids seen on them; (b) the chance of a date to minutes for any image near opposition, from its field area and depth."""
from common import *; from matplotlib.colors import LinearSegmentedColormap
D=load('random_tests'); O=D['plates']; d=load('density'); se=load('series'); M=np.array(d['M']); X_=D['expected']; R={1:'rnd',2:'tb',3:'nw'}
def rates(T):
    """share of right dates with one and with two or more asteroids seen, and asteroids seen per asteroid expected"""
    q=[o for o in O if o['test'] in T]; r=[np.mean([o['outcome']=='right' for o in q if min(o['seen'],2)==k]) for k in(1,2)]; return r[0],r[1],sum(o['seen'] for o in q)/sum(float(v) for t in T for v in X_[R[t]].values())
def chance(l,s): p1,p2,k=s; l=l*k; return p1*l*np.exp(-l)+p2*(1-np.exp(-l)*(1+l))
ALL=rates((1,2,3)); two=rates((1,2)); ex=lambda T:np.array([float(v) for t in T for v in X_[R[t]].values()]); right=lambda T:sum(o['outcome']=='right' and o['test'] in T for o in O)
print('rates, all: one %.3f, two or more %.3f, seen per expected %.2f | first two tests: %.3f %.3f %.2f'%(ALL+two)); print('all 90 plates: expected %.1f right, observed %d; set from tests 1 and 2: test 3 expected %.1f, observed %d (tests 1 and 2: %.1f and %d)'%(chance(ex((1,2,3)),ALL).sum(),right((1,2,3)),chance(ex((3,)),two).sum(),right((3,)),chance(ex((1,2)),two).sum(),right((1,2))))
l=ex((1,2,3))*ALL[2]; s=np.array([min(o['seen'],2) for o in O]); print('plates with 0/1/2+ seen: expected %.1f %.1f %.1f; observed %d %d %d'%(np.exp(-l).sum(),(l*np.exp(-l)).sum(),(1-np.exp(-l)*(1+l)).sum(),*[(s==k).sum() for k in(0,1,2)]))
f,(a,b)=plt.subplots(1,2,figsize=(7.2,3.0),gridspec_kw=dict(width_ratios=[.82,1])); C={k:[sum(o['outcome']==v and min(o['seen'],2)==k for o in O) for v in('right','wrong','none')] for k in(0,1,2)}; print(C)
for i,k in enumerate((0,1,2)):
    x=0; N=sum(C[k])
    for n,c,ink in zip(C[k],(BLUE,ORANGE,NONE),('white','white','#444444')):
        if n: h=100*n/N; a.bar(i,h-.8,bottom=x+.4,width=.62,color=c,lw=0); a.text(*((i,x+h/2) if h>5 else (i+.35,x+h/2)),str(n),ha='center' if h>5 else 'left',va='center',fontsize=7.6,fontweight='bold',color=ink if h>5 else '#444444'); x+=h
a.set_xticks([0,1,2],[f'none\n({sum(C[0])} plates)',f'one\n({sum(C[1])})',f'two or more\n({sum(C[2])})'],fontsize=7.4); a.tick_params(axis='x',length=0,labelcolor=INK); a.set_ylim(0,100); a.set_yticks([0,50,100],['0','50%','100%']); a.set_ylabel('Share of plates',labelpad=1); a.set_xlabel('Known asteroids seen on the plate'); a.set_title(f'(a) {len(O)} random plates',pad=20); a.legend(handles=[plt.Rectangle((0,0),1,1,color=k,label=l) for k,l in((BLUE,'Right night'),(ORANGE,'Wrong'),(NONE,'Inconclusive'))],loc='lower left',bbox_to_anchor=(-.02,1.0),ncol=3,fontsize=6.8,handlelength=.9,handletextpad=.4,columnspacing=1.,borderpad=0)
def dens(m,i):
    y=np.array(d['ast'][i]); g=y>1e-6; k=np.polyfit(M[g][:5],np.log10(y[g][:5]),1); return 10**np.where(m<M[g][0],np.polyval(k,m),np.interp(m,M[g],np.log10(y[g])))
CAP=15.5; vlim=lambda m:np.minimum(m-1.9,CAP)      # the pipeline predicts no asteroids fainter than this
A=np.logspace(np.log10(15),4,220); m=np.linspace(10,18,200); X,Y=np.meshgrid(A,m); Z=chance(X*dens(vlim(Y),0),ALL); cm=LinearSegmentedColormap.from_list('t',['#ffffff','#d4f1ea','#7ed6c1','#1fae93','#007560']); im=b.pcolormesh(X,Y,100*Z,cmap=cm,vmin=0,vmax=100,shading='gouraud',rasterized=True); b.contour(X,Y,Z,[.1,.5,.8],colors=INK,linewidths=[.7,1.3,.7])
for ar,lv,fc in((210,.1,'#f3fbf9'),(27,.5,'#a5e2d3'),(230,.8,'#1fae93')): b.text(ar,float(np.interp(lv,chance(ar*dens(vlim(m),0),ALL),m)),f'{lv:.0%}',fontsize=6.8,ha='center',va='center',bbox=dict(fc=fc,ec='none',pad=.8))
b.contour(X,Y,chance(X*dens(vlim(Y),4),ALL),[.5],colors=INK,linewidths=1.1,linestyles='dashed')
for k,v in se.items():
    if v['n']>=300: z=v['scale']<=450; b.plot(v['area'],v['lim'][1],'o',ms=4.6,color=BLUE if z else 'white',mec='white' if z else BLUE,mew=.6 if z else 1.1,zorder=5); print(k,'area %.0f, depth %.1f, scale %.0f: chance %.0f%%'%(v['area'],v['lim'][1],v['scale'],100*chance(v['area']*dens(vlim(np.array([v['lim'][1]])),0),ALL)[0]))
for k,dx,dy,ha in(('mc',.84,0,'right'),('mf',1.2,.05,'left'),('i',1.2,-.12,'left'),('rh',.93,-.5,'center'),('ai',1.,-.45,'center')): b.text(se[k]['area']*dx,se[k]['lim'][1]+dy,k,fontsize=6.8,ha=ha,va='center')
b.axvline(64,color=INK,lw=.8,ls=(0,(1,2)),zorder=3); b.set_xscale('log'); b.set_xlim(15,1e4); b.set_ylim(10,18); b.set_xlabel('Field area (square degrees)'); b.set_ylabel('Limiting magnitude',labelpad=2); b.set_title('(b) Chance of a date to minutes, near the ecliptic',x=-.1,pad=20); cb=f.colorbar(im,ax=b,pad=.02,aspect=26); cb.outline.set_visible(False); cb.set_ticks([0,25,50,75,100],labels=['0','25%','50%','75%','100%']); cb.ax.tick_params(labelsize=6.8,length=0)
b.legend(handles=[plt.Line2D([],[],ls='',marker='o',ms=4.6,color=BLUE,mec='white',label='Harvard series'),plt.Line2D([],[],ls='',marker='o',ms=4.6,mfc='white',mec=BLUE,mew=1.1,label='too coarse for star motions'),plt.Line2D([],[],color=INK,lw=1.1,ls='--',label='50% at 20–30° from the ecliptic')],loc='lower left',fontsize=6.2,handletextpad=.3,labelspacing=.25,frameon=True,framealpha=.85,edgecolor='none',borderpad=.2)
f.tight_layout(w_pad=1.6); save(f,'when_it_works')
Q=np.linspace(10,20,1000)
def reach(ar,lv,lat):
    """limiting magnitude at which the chance first reaches lv, or the highest chance"""
    c=chance(ar*dens(vlim(Q),lat),ALL); return '%.0f%% at depth %.1f'%(100*lv,Q[np.argmax(c>=lv)]) if c.max()>=lv else 'never %.0f%%, at most %.0f%%'%(100*lv,100*c.max())
for ar in(30,520): print('area',ar,'near the ecliptic:',reach(ar,.5,0),',',reach(ar,.8,0),'; at 20-30 deg:',reach(ar,.5,4))
print('density near the ecliptic at 14, 16, 17:',dens(np.array([14,16,17.]),0).round(3),'ratio to 20-30 deg:',(dens(np.array([14,16,17.]),0)/dens(np.array([14,16,17.]),4)).round(1))
print('chance at and beyond the cap (m_lim 17.4) by area, near the ecliptic and at 20-30 deg:',[(ar,round(float(chance(ar*dens(np.array([CAP]),0),ALL)[0]),2),round(float(chance(ar*dens(np.array([CAP]),4),ALL)[0]),2)) for ar in(5,15,30,64,150,520)],'; without the cap at m_lim 18:',[(ar,round(float(chance(ar*dens(np.array([16.1]),0),ALL)[0]),2)) for ar in(5,15,30,64)])
