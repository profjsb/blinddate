import csv,sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R,out=sys.argv[1:3]; ink,sub='#191919','#666666'; plt.rcParams.update({'font.family':'Helvetica','font.size':10,'text.color':ink,'axes.labelcolor':sub,'xtick.color':sub,'ytick.color':sub,'axes.edgecolor':'#cccccc'})
fig,(a,b)=plt.subplots(2,1,figsize=(9,8.6),height_ratios=[1.15,1])
q=list(csv.DictReader(open(R+'/barron_comparison.csv'))); LIM=10
yr=np.array([int(r['date'][:4])+(int(r['date'][5:7])-.5)/12 for r in q]); order=np.argsort(yr); x=np.arange(len(q))
for k,(col,c,m,lab) in enumerate((('barron','#f47230','s','Barron et al. 2008 (USNO-B, ~0.9° cutout)'),('wide','#257de0','o','This work (Gaia DR4, 2° field)'))):
    v=np.array([float(q[i][col]) for i in order]); inn=abs(v)<=LIM
    a.scatter(x[inn],v[inn],s=46,c=c,marker=m,edgecolor='white',linewidth=1,label=lab,zorder=3+k)
    for i in np.where(~inn)[0]:
        a.scatter(x[i],np.sign(v[i])*(LIM-.4),s=52,c=c,marker='^' if v[i]>0 else 'v',edgecolor='white',zorder=4); a.annotate('%+.0f yr'%v[i],(x[i],np.sign(v[i])*(LIM-.4)),xytext=(-7,0),textcoords='offset points',ha='right',va='center',fontsize=9,color=sub)
a.axhline(0,color='#999999',lw=1); a.set_ylim(-LIM-.6,LIM+.6); a.grid(axis='y',color='#eeeeee'); a.set_axisbelow(True)
ys=yr[order].astype(int); tk=[i for i in range(len(ys)) if i==0 or ys[i]!=ys[i-1]]; keep=[]
for i in tk:
    if not keep or i-keep[-1]>=2: keep.append(i)
a.set_xticks(keep,[str(ys[i]) for i in keep],rotation=45,ha='right',fontsize=9); a.set_ylabel('Estimated − logged date (years)'); a.set_xlabel('46 plates of M44, in date order')
a.set_title('Same plates, dated from star motions: median error cut from 2.6 to 0.36 yr',loc='left',fontsize=12,color=ink,pad=26); a.legend(frameon=False,ncol=2,loc='lower left',bbox_to_anchor=(-.01,1.0),fontsize=9)
q=[r for r in csv.DictReader(open(R+'/passband.csv')) if r['label']!='none']; rg=np.random.default_rng(3)
for j,(lab,n) in enumerate((('red','Red'),('yellow','Yellow'),('blue','Blue (no filter noted)'))):
    s=[r for r in q if r['label']==lab]; v=np.array([float(r['lam_syn']) for r in s]); e=np.array([float(r['lam_syn_err']) for r in s]); y=j+rg.uniform(-.24,.24,len(s))
    b.errorbar(v,y,xerr=e,fmt='none',ecolor='#9dc8f7',lw=1.2,zorder=2); b.scatter(v,y,s=46,c='#257de0',edgecolor='white',linewidth=1,zorder=3)
    b.text(712,j,'%d plates\nmedian %.0f nm'%(len(s),np.median(v)),va='center',fontsize=9,color=sub)
b.set_yticks([0,1,2],['Red','Yellow','Blue\n(no filter noted)'],color=ink); b.set_ylim(-.6,2.6); b.set_xlim(405,765); b.grid(axis='x',color='#eeeeee'); b.set_axisbelow(True); b.set_xlabel('Effective wavelength fitted from star brightness (nm)'); b.set_ylabel("Harvard's label")
b.set_title("Star brightness recovers each plate's filter",loc='left',fontsize=12,color=ink)
for z in(a,b): z.spines[['top','right']].set_visible(False)
plt.tight_layout(h_pad=2); plt.savefig(out,dpi=140)
