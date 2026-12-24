"""Star-motion dates and header times for 3,000 random images of the first Digitized Sky Survey."""
from common import *
D=load('survey'); I=np.array([[r[0],r[1],r[2],r[3]] for r in D['images']]); F=[r[4] for r in D['images']]; f,(a,b)=plt.subplots(1,2,figsize=(7.2,3.1),gridspec_kw=dict(width_ratios=[1.25,1],left=.065,right=.99,top=.92,bottom=.135,wspace=.2)); N={1:('Palomar, north',ORANGE),0:('UK Schmidt, south',BLUE)}
for n,(t,k) in N.items():
    g=I[:,3]==n; fl=np.array([x!='' for x in F]); a.plot(I[g&~fl,0],I[g&~fl,1],'.',ms=2.6,color=k,alpha=.4,mew=0); a.plot(I[g&fl,0],I[g&fl,1],'o',ms=4.2,mfc='none',mec=k,mew=1); print(t,g.sum(),'images, median error %.3f yr, flagged %d'%(np.median(abs(I[g,1])),(g&fl).sum()))
    x0,ha=((1948.8,'left'),(1992.2,'right'))[1-n]; a.text(x0,6.1,f'{t}\n{g.sum()} images\nmedian error {np.median(abs(I[g,1])):.2f} yr',ha=ha,va='top',fontsize=7.2,linespacing=1.3)
for p,(dx,dy,ha) in {'XE217':(.8,-.15,'left'),'S673':(-.8,-.0,'right'),'S402':(-.8,0,'right'),'S075':(-.8,0,'right'),'S390':(.8,0,'left')}.items(): q=I[[x==p for x in F]]; a.text(q[:,0].mean()+dx,q[:,1].mean()+dy,p,ha=ha,va='center',fontsize=6.8)
print('smallest and largest error drawn',I[:,1].min(),I[:,1].max()); a.axhline(0,color=AXIS,lw=.7,zorder=0); a.set_xlim(1948,1993); a.set_ylim(-11.6,6.4); a.set_xlabel('Date in the header'); a.set_ylabel('Star-motion date minus header (yr)',labelpad=2); a.set_title('(a) Dates from star motions')
a.plot([],[],'o',ms=4.2,mfc='none',mec=TICK,mew=1,label='suspect: off by more than 1 yr and 4σ'); a.legend(loc='lower left',handletextpad=.2,borderpad=0)
T=np.array(D['trails']); B=np.arange(-37,37.1,2)
for n,(t,k) in N.items(): h=np.histogram(T[T[:,1]==n,0],B)[0]; b.bar(B[:-1]+1+(-.44 if n else .44),h,.88,color=k,lw=0,label=f'{t} ({h.sum()})'); print(t,'trails',h.sum(),'near 0:',((abs(T[:,0])<2)&(T[:,1]==n)).sum(),'near +24:',((abs(T[:,0]-24)<2)&(T[:,1]==n)).sum())
b.set_xlim(-37,37); b.set_ylim(0,55); b.set_xticks([-24,-12,0,12,24]); b.set_xlabel('Trail time minus header time (h)'); b.set_ylabel('Matched asteroid trails',labelpad=2); b.set_title('(b) Header times against asteroids'); b.legend(loc='upper left',borderpad=0); b.text(24,47,'one day later',ha='center',va='bottom',fontsize=6.8)
save(f,'survey')
