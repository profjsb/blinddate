"""Appendix: scatter of star positions about the refitted solution, against plate scale."""
from common import *
X=load('star_motions')['scatter']; x,s,e=(np.array([q[i] for q in X],float) for i in(1,2,3)); mf=np.array([q[0][:2]=='mf' for q in X]); j=x*np.exp(np.random.default_rng(3).normal(0,.018,len(x))); f,a=plt.subplots(figsize=(3.4,2.7))
for q,c,m,t in((~mf,BLUE,'o','Other telescopes'),(mf,ORANGE,'s','MF telescope')): a.plot(j[q],s[q],m,ms=4.2,color=c,mec='white',mew=.6,label=f'{t} ({q.sum()})')
k=np.median(s/x)*1000; t=np.array([54,225]); a.plot(t,t*k/1000,color=INK,lw=1); a.text(56,.52,f'{k:.1f} µm on the plate',fontsize=7); a.set_xscale('log'); a.set_yscale('log'); a.set_xticks([60,100,170],['60','100','170']); a.set_yticks([.2,.5,1],['0.2','0.5','1']); a.minorticks_off(); a.set_xlim(52,235); a.set_xlabel('Plate scale (arcsec/mm)'); a.set_ylabel('Scatter of star positions (arcsec)'); a.grid(axis='y',color='#eeeeee',lw=.7); a.set_axisbelow(True); a.legend(loc='lower right',handletextpad=.2)
for lo,hi in((0,110),(110,300)): q=(x>lo)&(x<=hi); print('scale %d-%d: %d plates, median error %.2f yr'%(lo,hi,q.sum(),np.median(e[q])))
print(len(x),'plates, %.2f µm'%k); f.tight_layout(); save(f,'position_scatter')
