"""The bandpass. (a) scatter about the fitted response curve against trial wavelength, one plate of each kind; (b) fitted wavelength of the 77 labelled plates."""
from common import *
D=load('filter'); L=np.array(D['wavelength']); col=dict(blue=BLUE,yellow='#f2a600',red=ORANGE); f,(a,b)=plt.subplots(2,1,figsize=(3.4,4.3),height_ratios=[1.1,1])
for k in('blue','yellow','red'):
    c=np.array(D['curves'][k]['curve']); y=c/c.min(); g=y<2.05; i=int(np.argmin(y)); a.plot(L[g],y[g],color=col[k],lw=2); a.plot(L[i],1,'o',ms=5.5,color=col[k],mec='white',mew=1); a.text(L[i]+dict(blue=0,yellow=-14,red=16)[k],.945,f"{k.capitalize()}\n{D['curves'][k]['plate']}",ha='center',va='top',fontsize=6.8); print(k,D['curves'][k]['plate'],L[i])
a.set_ylim(.72,2.05); a.set_xlim(350,810); a.set_ylabel('Scatter / minimum scatter'); a.set_xlabel('Trial wavelength (nm)'); a.set_title('(a) Fit for one plate of each kind'); a.grid(axis='y',color='#eeeeee'); a.set_axisbelow(True); rg=np.random.default_rng(3)
for j,k in enumerate(('red','yellow','blue')):
    s=[q for q in D['plates'] if q[1]==k]; v,e=np.array([q[2] for q in s]),np.array([q[3] for q in s]); y=j+rg.uniform(-.25,.25,len(s)); b.errorbar(v,y,xerr=e,fmt='none',ecolor='#cccccc',lw=.9,zorder=2); b.plot(v,y,'o',ms=4.5,color=col[k],mec='white',mew=.6,zorder=3); b.text(805 if k=='blue' else 356,j,f'{len(s)} plates\nmedian {np.median(v):.0f} nm',ha='right' if k=='blue' else 'left',va='center',fontsize=6.8); print(k,len(s),'median %.0f, range %.0f-%.0f, error bars to %.0f'%(np.median(v),v.min(),v.max(),(v+e).max()))
b.set_yticks([0,1,2],['Red','Yellow','Blue']); b.tick_params(axis='y',labelcolor=INK); b.set_ylim(-.5,2.5); b.set_xlim(350,810); b.grid(axis='x',color='#eeeeee'); b.set_axisbelow(True); b.set_xlabel('Fitted effective wavelength (nm)'); b.set_ylabel('Harvard record'); b.set_title('(b) All plates with a known filter')
f.tight_layout(h_pad=1.2); save(f,'filter')
