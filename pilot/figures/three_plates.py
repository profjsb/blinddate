"""Three plates with known dates: what each clock leaves. Left: probability by date. Middle: asteroid log-likelihood ratio around the logged time. Right: cutouts at three of the matched asteroids."""
from common import *; from astropy.io import fits; from astropy.time import Time
T=load('three_plates'); C=[BLUE,GRAY,ORANGE,TEAL]; N=['Star motions','+ night','+ variables','+ asteroids']; R=[('i30090','1903, 8-inch (163″/mm), 13 min'),('rh05820','1934, 3-inch (390″/mm), 63 min'),('mc35264','1947, 16-inch (98″/mm), 60 min')]
def dur(d): return f'{d/365.25:.1f} yr' if d>365 else f'{d:.0f} d' if d>=10 else f'{d:.1f} d' if d>=1 else f'{d*1440:.0f} min'
f=plt.figure(figsize=(7.4,6.6)); G=f.add_gridspec(3,1,left=.105,right=.99,top=.945,bottom=.07,hspace=.5)
for r,(p,ti) in enumerate(R):
    d=T[p]; g=G[r].subgridspec(1,3,width_ratios=[2.4,1.1,2.9],wspace=.25); a=g[0].subgridspec(4,1,hspace=.12); y0,lg=(Time(d[k],format='jd').decimalyear for k in('day0','logged'))
    for k,ks in zip(range(4),(0,1,3,4)):
        x=f.add_subplot(a[k]); w=np.array(d['daily'][k]); t=y0+np.arange(len(w))/365.25; w=w/w.max(); x.fill_between(t,0,w,color=C[k],lw=0,step='mid') if k<3 else x.vlines(t[w>.01],0,1,color=C[k],lw=1.6)
        if k in(1,2): x.vlines(t[w>.02],0,w[w>.02],color=C[k],lw=.5)
        if k==0: x.plot([lg],[1.17],marker='v',ms=4,color=INK,clip_on=False,lw=0); x.set_title(f'{p}   {ti}',fontsize=8.2,fontweight='bold',pad=9,x=-.255)
        x.set_xlim(t[0],t[-1]); x.set_ylim(0,1.08); x.set_yticks([]); x.spines['left'].set_visible(False); x.text(-.012,.5,N[k],transform=x.transAxes,ha='right',va='center',fontsize=7); x.text(.995,.8,dur(d['stages'][ks]['days95']),transform=x.transAxes,ha='right',va='center',fontsize=7.5,fontweight='bold',bbox=dict(fc='white',ec='none',pad=.8,alpha=.85))
        if k<3: x.set_xticks([])
        else: x.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5,integer=True)); x.xaxis.set_major_formatter('{x:.0f}')
    x=f.add_subplot(g[1]); x.plot(d['minutes'],d['score'],color=TEAL,lw=1.6); x.axvline(0,color=INK,lw=.8,ls=(0,(3,2))); x.set_xlim(-240,240); x.set_xticks([-180,0,180]); x.set_xlabel('Minutes from the logged time',fontsize=7.2); x.tick_params(labelsize=7); x.set_ylabel('Asteroid ln L',fontsize=7.2,labelpad=2); m=round(d['final']); x.set_title(f'{abs(m)} min {"after" if m>0 else "before"} the log',fontsize=7.4,loc='center',pad=4)
    b=g[2].subgridspec(1,3,wspace=.1)
    for k,q in enumerate(d['cut']):
        fn=f'{DATA}/cutouts/{p}_{q[1]}.fits'; im=fits.getdata(fn).astype(float); n=im.shape[0]//2; hw=int(150/3600/abs(fits.getheader(fn)['CD1_1'])); c=im[n-hw:n+hw+1,n-hw:n+hw+1]; lo,hi=np.percentile(im[n-3*hw:n+3*hw,n-3*hw:n+3*hw],[2,99.7]); x=f.add_subplot(b[k]); inv=np.median(im)>(lo+hi)/2
        x.imshow(c,origin='lower',cmap='gray' if inv else 'gray_r',vmin=lo,vmax=hi,interpolation='nearest'); e=hw/150.; x.plot([hw+18*e,hw+45*e],[hw,hw],color=TEAL,lw=1.4); x.plot([hw,hw],[hw+18*e,hw+45*e],color=TEAL,lw=1.4); x.set_xticks([]); x.set_yticks([])
        for sp in x.spines.values(): sp.set_visible(True); sp.set_color('#cccccc')
        x.set_title(q[1],fontsize=7.6,pad=3,loc='center'); x.set_xlabel(f'V = {q[4]:.1f}\n{q[5]:.0f}″ away',fontsize=6.9,labelpad=3,linespacing=1.2)
    print(p,[dur(s['days95']) for s in d['stages']],'best minus logged',['%+.2f'%s['best_minus_logged_d'] for s in d['stages']],'final %+.1f ± %.1f min'%(d['final'],d['final_sd']),'stars',d['npul'],'+',d['neb'])
save(f,'three_plates')
