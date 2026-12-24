"""Three plates with known dates: what each clock leaves. Left: probability by date after each stage. Middle: asteroid score by hour on the chosen night. Right: plate cutouts at the predicted positions."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,io,contextlib,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits; from astropy.time import Time
S,O=bdpaths.root(sys.argv[1]),sys.argv[2]; P=json.load(open(S+'/show/plates.json')); L=json.load(open(S+'/show/cut/list.json'))
plt.rcParams.update({'font.family':'sans-serif','font.size':7.8,'axes.edgecolor':'#999999','text.color':'#191919','axes.labelcolor':'#191919','xtick.color':'#666666','ytick.color':'#666666','axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
C=['#257de0','#8a8a8a','#f47230','#00b894']; N=['Proper motion','+ night comb','+ variables','+ asteroids']
R=[('i30090','14.0','1903, 8-inch (163″/mm), 13 min'),('rh05820','13.7','1934, 3-inch (390″/mm), 63 min'),('mc35264','15.5','1947, 16-inch (98″/mm), 60 min')]
def dur(d): return f'{d/365.25:.1f} yr' if d>365 else f'{d:.0f} d' if d>=10 else f'{d:.1f} d' if d>=1 else f'{d*1440:.0f} min'
f=plt.figure(figsize=(7.4,6.6)); G=f.add_gridspec(3,1,left=.115,right=.99,top=.945,bottom=.07,hspace=.5)
for r,(p,vl,ti) in enumerate(R):
    d=json.load(open(f'{S}/show/stageseb_{p}.json')); g=G[r].subgridspec(1,3,width_ratios=[2.5,1.1,2.75],wspace=.27); a=g[0].subgridspec(4,1,hspace=.12); y0=Time(d['day0'],format='jd').decimalyear; lg=Time(d['logged'],format='jd').decimalyear
    for k,ks in zip(range(4),(0,1,3,4)):
        x=f.add_subplot(a[k]); w=np.array(d['daily'][k]); t=y0+np.arange(len(w))/365.25; w=w/w.max(); x.fill_between(t,0,w,color=C[k],lw=0,step='mid') if k<3 else x.vlines(t[w>.01],0,1,color=C[k],lw=1.6)
        if k in(1,2): x.vlines(t[w>.02],0,w[w>.02],color=C[k],lw=.5)
        x.plot([lg],[1.17],marker='v',ms=4,color='#191919',clip_on=False,lw=0) if k==0 else None
        x.set_xlim(t[0],t[-1]); x.set_ylim(0,1.08); x.set_yticks([]); x.spines['left'].set_visible(False); x.text(-.012,.5,N[k],transform=x.transAxes,ha='right',va='center',fontsize=7); x.text(.995,.8,dur(d['stages'][ks]['days95']),transform=x.transAxes,ha='right',va='center',fontsize=7.5,fontweight='bold',bbox=dict(fc='white',ec='none',pad=.8,alpha=.85))
        if k<3: x.set_xticks([])
        else: x.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5,integer=True)); x.xaxis.set_major_formatter('{x:.0f}')
        if k==0: x.set_title(f'{p}   {ti}',loc='left',fontsize=8.2,fontweight='bold',pad=9,x=-.27)
    ns={'__file__':__file__}; av=sys.argv; sys.argv=['x',S,p,vl]
    with contextlib.redirect_stdout(io.StringIO()): exec(open(bdpaths.code('astmatch.py')).read().split('# candidate instants')[0],ns)
    sys.argv=av; x=f.add_subplot(g[1]); h=np.arange(-240,241,2)/1440.; s=np.array([ns['score'](d['logged']+q) for q in h]); x.plot(h*1440,s,color=C[3],lw=1.6); x.axvline(0,color='#191919',lw=.8,ls=(0,(3,2))); x.set_xlim(-240,240); x.set_xticks([-180,0,180]); x.set_xlabel('Minutes from logged time',fontsize=7.2); x.tick_params(labelsize=7); x.set_ylabel('Asteroid score, ln L',fontsize=7.2,labelpad=2)
    b=g[2].subgridspec(1,3,wspace=.06)
    for k,q in enumerate([q for q in L if q[0]==p][:3]):
        im=fits.getdata(f'{S}/show/cut/{p}_{q[1]}.fits').astype(float); hd=fits.getheader(f'{S}/show/cut/{p}_{q[1]}.fits'); n=im.shape[0]//2; hw=int(150/3600/abs(hd['CD1_1'])); c=im[n-hw:n+hw+1,n-hw:n+hw+1]; lo,hi=np.percentile(im[n-3*hw:n+3*hw,n-3*hw:n+3*hw],[2,99.7]); x=f.add_subplot(b[k]); inv=np.median(im)>(lo+hi)/2
        x.imshow(c,origin='lower',cmap='gray' if inv else 'gray_r',vmin=lo,vmax=hi,interpolation='nearest'); z=hw; e=hw/150.; x.plot([z+18*e,z+45*e],[z,z],color='#00b894',lw=1.4); x.plot([z,z],[z+18*e,z+45*e],color='#00b894',lw=1.4); x.set_xticks([]); x.set_yticks([])
        for sp in x.spines.values(): sp.set_visible(True); sp.set_color('#cccccc')
        x.set_title(q[1],fontsize=7.6,pad=3); x.set_xlabel(f'V = {q[4]:.1f}, {q[5]:.0f}″ off',fontsize=7,labelpad=3)
f.savefig(O+'/showcase.pdf',dpi=300); f.savefig(O+'/showcase.png',dpi=190)
