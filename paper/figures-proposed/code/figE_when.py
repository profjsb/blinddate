"""When does it work? (a) outcome of the 60 random plates against the number of asteroids seen on them; (b) the chance of a date to minutes for any image, from its field area and depth."""
from common import *; import json; from matplotlib.colors import LinearSegmentedColormap
T=json.load(open(DATA+'/when.json')); K={0:[],1:[],2:[]}
for p,v,npr,ns,nv,*_ in T: K[min(ns,2)].append((v,nv))
C={k:[sum(v==o for v,_ in q) for o in('right','wrong','none')] for k,q in K.items()}; print(C); p1,p2=C[1][0]/sum(C[1]),C[2][0]/sum(C[2])
for k in(1,2): q=K[k]; print(k,'seen: with 20+ variables',sum(v=='right' for v,n in q if n>=20),'of',sum(n>=20 for v,n in q),'| fewer',sum(v=='right' for v,n in q if n<20),'of',sum(n<20 for v,n in q))
f,(a,b)=plt.subplots(1,2,figsize=(7.2,3.0),gridspec_kw=dict(width_ratios=[.82,1]))
for i,k in enumerate((0,1,2)):
    x=0; N=sum(C[k])
    for n,c,ink in zip(C[k],(BLUE,ORANGE,'#dcdcdc'),('white','white','#444444')):
        if n: h=100*n/N; a.bar(i,h-.8,bottom=x+.4,width=.62,color=c,lw=0); a.text(i,x+h/2,str(n),ha='center',va='center',fontsize=7.6,fontweight='bold',color=ink); x+=h
a.set_xticks([0,1,2],[f'none\n({sum(C[0])} plates)',f'one\n({sum(C[1])})',f'two or more\n({sum(C[2])})'],fontsize=7.4); a.tick_params(axis='x',length=0,labelcolor=INK); a.set_ylim(0,100); a.set_yticks([0,50,100],['0','50%','100%']); a.set_ylabel('Share of plates',labelpad=1); a.set_xlabel('Known asteroids seen on the plate'); a.set_title('(a) The 60 random plates',pad=20); a.legend(handles=[plt.Rectangle((0,0),1,1,color=k,label=l) for k,l in((BLUE,'Right night'),(ORANGE,'Wrong'),('#dcdcdc','No answer'))],loc='lower left',bbox_to_anchor=(-.02,1.0),ncol=3,fontsize=6.8,handlelength=.9,handletextpad=.4,columnspacing=1.,borderpad=0)
# (b) Poisson number of asteroids seen, times the success rates in (a)
d=json.load(open(S+'/dens/density.json')); se=json.load(open(S+'/dens/series.json')); M=np.array(d['M']); SEEN=.62
def dens(m,i):
    y=np.array(d['ast'][i]); g=y>1e-6; k=np.polyfit(M[g][:5],np.log10(y[g][:5]),1); return 10**np.where(m<M[g][0],np.polyval(k,m),np.interp(m,M[g],np.log10(y[g])))
def chance(l): l=l*SEEN; return p1*l*np.exp(-l)+p2*(1-np.exp(-l)*(1+l))
A=np.logspace(np.log10(15),4,220); m=np.linspace(10,18,200); X,Y=np.meshgrid(A,m); Z=chance(X*dens(Y-1.9,0)); cm=LinearSegmentedColormap.from_list('t',['#ffffff','#d4f1ea','#7ed6c1','#1fae93','#007560']); im=b.pcolormesh(X,Y,100*Z,cmap=cm,vmin=0,vmax=100,shading='gouraud',rasterized=True); q=b.contour(X,Y,Z,[.1,.5,.8],colors=INK,linewidths=[.7,1.3,.7]); [b.text(ar,float(np.interp(lv,chance(ar*dens(m-1.9,0)),m)),f'{lv:.0%}',fontsize=6.8,ha='center',va='center',bbox=dict(fc=fc,ec='none',pad=.8)) for ar,lv,fc in((45,.1,'#f3fbf9'),(27,.5,'#a5e2d3'),(230,.8,'#1fae93'))]; b.contour(X,Y,chance(X*dens(Y-1.9,4)),[.5],colors=INK,linewidths=1.1,linestyles='dashed')
for k,v in se.items():
    if v['n']>=300: b.plot(v['area'],v['lim'][1],'o',ms=4.6,color=BLUE if v['scale']<=450 else 'white',mec='white' if v['scale']<=450 else BLUE,mew=.6 if v['scale']<=450 else 1.1,zorder=5)
for k,dx,dy,ha in(('mc',1.17,0,'left'),('mf',1.2,.05,'left'),('i',1.2,-.12,'left'),('rh',1.,-.32,'center'),('ai',1.,-.33,'center')): b.text(se[k]['area']*dx,se[k]['lim'][1]+dy,k,fontsize=6.8,ha=ha,va='center')
b.set_xscale('log'); b.set_xlim(15,1e4); b.set_ylim(10,18); b.set_xlabel('Field area (square degrees)'); b.set_ylabel('Limiting magnitude',labelpad=2); b.set_title('(b) Chance of a date to minutes, near the ecliptic',x=-.1,pad=20); cb=f.colorbar(im,ax=b,pad=.02,aspect=26); cb.outline.set_visible(False); cb.set_ticks([0,25,50,75,100],labels=['0','25%','50%','75%','100%']); cb.ax.tick_params(labelsize=6.8,length=0)
b.legend(handles=[plt.Line2D([],[],ls='',marker='o',ms=4.6,color=BLUE,mec='white',label='Harvard series'),plt.Line2D([],[],ls='',marker='o',ms=4.6,mfc='white',mec=BLUE,mew=1.1,label='too coarse for star motions'),plt.Line2D([],[],color=INK,lw=1.1,ls='--',label='50% at 20–30° from the ecliptic')],loc='lower left',fontsize=6.2,handletextpad=.3,labelspacing=.25,frameon=True,framealpha=.85,edgecolor='none',borderpad=.2)
W={}
for R,k in(('rnd','nfaint'),('tb','nexp')): l=np.array([q[k] for q in json.load(open(f'{S}/{R}/fresh/sample.json'))],float); pr=[q['plate'] for q in json.load(open(f'{S}/{R}/fresh/sample.json'))]; o=sum(t[1]=='right' for t in T if t[0] in pr); print(R,'model expects %.1f right; observed %d'%(chance(l).sum(),o))
f.tight_layout(w_pad=1.6); save(f,'E_when_it_works')
