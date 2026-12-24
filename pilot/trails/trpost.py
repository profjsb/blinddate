"""After the fact (not part of the rule fixed before the full run): effect of asteroid speed, and a figure. usage: trpost.py OUT.png"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import map_coordinates,gaussian_filter; from scipy.stats import spearmanr,mannwhitneyu
S=bdpaths.DATA+'/trail/'
Z=[z for z in json.load(open(S+'score.json'))['asteroids'] if 't' in z and z['off']<6]
def plates(q):
    d={}
    for z in q: d.setdefault(z['plate'],[]).append(z)
    o=[]
    for p,k in d.items():
        w=np.array([1/z['e']**2 for z in k]); t=float((w*[z['t'] for z in k]).sum()/w.sum()); o.append((p,t,float(w.sum()**-.5),k[0]['exp'],len(k)))
    return o
print('asteroids matched within 6 arcsec and fitted',len(Z))
for cut in (9,-1):
    print('point source rejected by >9' if cut>0 else 'no cut on point-source rejection')
    for lo,hi in((0,15),(15,25),(25,99)):
        q=[z for z in Z if lo<=z['speed']<hi and z['dchi_star']>cut]; r=np.array([z['t']/z['exp'] for z in q])
        print('  speed %d-%d: n %d ratio median %.2f, 16-84%% %.2f-%.2f, within 25%% %d'%(lo,hi,len(q),np.median(r),*np.percentile(r,[16,84]),(abs(r-1)<.25).sum()))
    P=plates([z for z in Z if z['speed']>=25 and z['dchi_star']>cut]); t=np.array([p[1] for p in P]); x=np.array([p[3] for p in P]); e=np.array([p[2] for p in P]); r=t/x
    print('  speed>=25: plates',len(P),'ratio median %.2f 16-84%% %.2f-%.2f within 25%% %d, |err| median %.0f min, max %.0f, err/sigma rms %.1f'%(np.median(r),*np.percentile(r,[16,84]),(abs(r-1)<.25).sum(),np.median(abs(t-x)),abs(t-x).max(),np.sqrt(np.mean(((t-x)/e)**2))),'spearman %.2f p %.4f'%tuple(spearmanr(t,x)))
    for a,b in((0,30),(40,50),(55,70),(110,125)):
        k=(x>=a)&(x<=b)
        if k.any(): print('    logged %d-%d min: %d plates, median measured %.0f, range %.0f-%.0f'%(a,b,k.sum(),np.median(t[k]),t[k].min(),t[k].max()))
    print('    short (<=70) vs long (>=110) Mann-Whitney one-sided p %.5f'%mannwhitneyu(t[x>=110],t[x<=70],alternative='greater').pvalue)
P=plates([z for z in Z if z['speed']>=25 and z['dchi_star']>9]); t=np.array([p[1] for p in P])
for p in sorted(P,key=lambda p:p[3]): print('   %s log %.0f measured %.0f +- %.0f (%d)'%(p[0],p[3],p[1],p[2],p[4]))
EX=[('ma05884','1128'),('mf29218','1145'),('ir01636','241'),('rb15692','80')]
plt.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'text.color':'#191919','axes.edgecolor':'#999999'})
f=plt.figure(figsize=(8.6,3.7)); gs=f.add_gridspec(2,5,width_ratios=[1,1,.18,1.3,1.3],wspace=.12,hspace=.34)
for i,(p,n) in enumerate(EX):
    z=[z for z in Z if z['plate']==p and z['name'].split()[0]==n][0]; h=fits.open(f"{S}cut/{p}_{n}.fits")[0]; D=h.data.astype(float); w=WCS(h.header); c=np.cos(np.radians(z['dec']))
    p0=np.array(w.all_world2pix(z['ra'],z['dec'],0)); p1=np.array(w.all_world2pix(z['ra']+z['vra']/3600/c,z['dec']+z['vdec']/3600,0)); u=(p1-p0)/np.hypot(*(p1-p0)); m=np.median(D)
    if np.percentile(D,99.9)-m<m-np.percentile(D,.1): D=2*m-D
    g=np.linspace(-80,80,161); A,B=np.meshgrid(g,g)      # A = arcsec to the right (west), B = arcsec up (north)
    X_,Y_=w.all_world2pix(z['ra']-A/3600/c,z['dec']+B/3600,0); I=map_coordinates(gaussian_filter(D,.8),[Y_,X_],order=1); s=1.48*np.median(abs(I-np.median(I))); pk=I[60:101,60:101].max()
    ax=f.add_subplot(gs[i//2,i%2]); ax.imshow(-I,cmap='gray',vmin=-pk,vmax=-np.median(I)+2*s,extent=[-80,80,-80,80],origin='lower')
    e=np.array([-z['vra'],z['vdec']])/np.hypot(z['vra'],z['vdec']); L=z['speed']*z['exp']/60; n=np.array([-e[1],e[0]]); n=n if n[1]<0 else -n; a_=20*n-L/2*e; b_=20*n+L/2*e; ax.plot([a_[0],b_[0]],[a_[1],b_[1]],color='#f47230',lw=2.2); ax.set_xlim(-80,80); ax.set_ylim(-80,80); ax.set_xticks([]); ax.set_yticks([])
    if i==0:
        for q,(dx,dy) in {'N':(0,26),'E':(-26,0)}.items(): ax.annotate('',xy=(72+dx,-72+dy),xytext=(72,-72),arrowprops=dict(arrowstyle='-|>',color='#191919',lw=.9,mutation_scale=7)); ax.text(72+dx*1.32,-72+dy*1.32,q,fontsize=6.5,ha='center',va='center')
    for q in ax.spines.values(): q.set_visible(True)
    ax.set_title(f"{z['name'].split(' ',1)[1]}, {z['exp']:.0f} min\nmeasured {z['t']:.0f} ± {z['e']:.0f}",fontsize=7.6,pad=3)
ax=f.add_subplot(gs[:,3:]); ax.plot([0,155],[0,155],color='#aaaaaa',lw=1); sl=plates([z for z in Z if z['speed']<25 and z['dchi_star']>9]); j=lambda k:np.random.default_rng(k).uniform(-2.2,2.2)
ax.plot([p[3]+j(k) for k,p in enumerate(sl)],[p[1] for p in sl],'o',ms=4.5,mfc='white',mec='#9a9a9a',label='Slow asteroids (under 25″/h)')
ax.errorbar([p[3]+j(k+50) for k,p in enumerate(P)],t,[p[2] for p in P],fmt='o',ms=5.5,color='#257de0',mec='white',mew=.6,elinewidth=.9,label='Fast asteroids (25″/h or more)')
ax.set_xlabel('Logged exposure (min)'); ax.set_ylabel('Exposure from trails (min)'); ax.set_xlim(0,140); ax.set_ylim(0,160); ax.legend(fontsize=7,frameon=False,loc='upper left',handletextpad=.3); f.savefig(sys.argv[1],dpi=170,bbox_inches='tight')
