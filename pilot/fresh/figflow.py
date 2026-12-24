"""(a) Which clock to use, from plate scale, field size and depth. (b) Field-size/depth plane: lines where a typical field holds two matched asteroids or three RR Lyrae stars; Harvard series on top."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,Polygon
S,O=bdpaths.root(sys.argv[1]),sys.argv[2]; d=json.load(open(S+'/dens/density.json')); se=json.load(open(S+'/dens/series.json')); M=np.array(d['M'])
plt.rcParams.update({'font.family':'sans-serif','font.size':7.6,'axes.edgecolor':'#999999','text.color':'#191919','axes.labelcolor':'#191919','xtick.color':'#666666','ytick.color':'#666666','axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
f=plt.figure(figsize=(7.4,4.9)); a=f.add_axes([.005,.01,.60,.95]); a.set_xlim(0,100); a.set_ylim(0,100); a.axis('off')
def box(x,y,w,h,t,ec='#999999',fc='white',b=None):
    a.add_patch(FancyBboxPatch((x-w/2,y-h/2),w,h,boxstyle='round,pad=0,rounding_size=1.4',fc=fc,ec=ec,lw=1.1))
    if b: a.text(x,y+h/2-2.5,b,ha='center',va='center',fontsize=7.8,fontweight='bold'); a.text(x,y-2,t,ha='center',va='center',fontsize=6.9,linespacing=1.25)
    else: a.text(x,y,t,ha='center',va='center',fontsize=6.9,linespacing=1.25)
def dia(x,y,w,h,t): a.add_patch(Polygon([(x-w/2,y),(x,y+h/2),(x+w/2,y),(x,y-h/2)],fc='#f4f4f4',ec='#666666',lw=1.1)); a.text(x,y,t,ha='center',va='center',fontsize=7.2,fontweight='bold',linespacing=1.2)
def ar(x0,y0,x1,y1,t=None,tx=0,ty=0,ha='center'):
    a.annotate('',(x1,y1),(x0,y0),arrowprops=dict(arrowstyle='-|>',color='#666666',lw=1,shrinkA=0,shrinkB=0,mutation_scale=8))
    if t: a.text((x0+x1)/2+tx,(y0+y1)/2+ty,t,ha=ha,va='center',fontsize=6.8,color='#444444')
def ln(x,y): a.plot(x,y,color='#666666',lw=1,solid_capstyle='butt')
box(50,94,64,10,'Blind astrometric solution, then match to Gaia:\nposition, plate scale, field area Ω, limiting magnitude m',b='1  Where, how wide, how deep')
ar(50,89,50,85); dia(50,78.5,30,13,'Plate scale?')
box(17,60,31,16,'Refit WCS with the date\n@FINE@',ec='#257de0',b='2a  Proper motion')
box(50,60,29,16,'Same fit;\n@MED@',ec='#257de0',b='2b  Proper motion')
box(83,60,29,16,'Too coarse to use.\nWindow = working life\nof the telescope',b='2c  No stellar date')
ln([35,17],[78.5,78.5]); ar(17,78.5,17,68); a.text(17,80.3,'≤ 205″/mm',ha='center',fontsize=6.9,color='#444444'); ar(50,72,50,68); a.text(51.5,70.2,'205–450',ha='left',va='center',fontsize=6.9,color='#444444'); ln([65,83],[78.5,78.5]); ar(83,78.5,83,68); a.text(83,80.3,'> 450″/mm',ha='center',fontsize=6.9,color='#444444')
for x in(17,83): ln([x,x],[52,49.5])
ln([17,83],[49.5,49.5]); ln([50,50],[52,49.5]); ar(50,49.5,50,47)
box(50,42.5,64,9,'Sun down, field up at the telescope: ~18% of hours left',ec='#8a8a8a',b='3  Night comb'); ar(50,38,50,35.9)
dia(50,28.5,44,14.5,'Asteroids expected:\nΩ × n(m−1.9, β) ≥ 4?')
box(17,12,31,15,'Two or more must agree\non one time: ± 5–20 min.\nMirrored field as control',ec='#00b894',b='4a  Asteroids')
box(83,12,29,15,'Miras: season to weeks\nRR Lyrae, δ Scuti: hours,\nbut many equal answers',ec='#f47230',b='4b  Variables')
ln([28,17],[28.5,28.5]); ar(17,28.5,17,19.5); a.text(23,30.3,'yes',ha='center',fontsize=7); ln([72,83],[28.5,28.5]); ar(83,28.5,83,19.5); a.text(77,30.3,'no',ha='center',fontsize=7)
box(50,12,25,15,'Agree: report the date.\nIf not: report all\ndates still allowed',b='5  Cross-check'); ar(32.5,12,37.5,12); ar(68.5,12,62.5,12)
b=f.add_axes([.69,.115,.285,.80]); A=np.logspace(0,4,200)
def need(dens,n,loss): # limiting magnitude at which area*density(m-loss)=n
    g=dens>1e-6; lg,m=np.log10(dens[g]),M[g]; k=np.polyfit(m[:5],lg[:5],1); mm=np.r_[np.arange(6,m[0],.5),m]; ll=np.r_[np.polyval(k,np.arange(6,m[0],.5)),lg]; return np.interp(np.log10(n/A),ll,mm,left=np.nan,right=np.nan)+loss   # log-linear extension below mag 10
y1=need(np.array(d['ast'][0]),4,1.9); y2=need(np.array(d['ast'][4]),4,1.9); y3=need(np.array(d['var']['RR Lyrae']['halo']),3,1.)
b.fill_between(A,y1,19,color='#00b894',alpha=.10,lw=0); b.plot(A,y1,color='#00b894',lw=1.8); b.plot(A,y2,color='#00b894',lw=1.8,ls=(0,(4,2))); b.plot(A,y3,color='#f47230',lw=1.8)
mk={'fine':('o','#257de0'),'med':('s','#257de0'),'patrol':('D','#8a8a8a')}
for k,v in se.items():
    if v['n']<300: continue
    g='fine' if v['scale']<=205 else 'med' if v['scale']<=450 else 'patrol'; b.plot(v['area'],v['lim'][1],mk[g][0],ms=5,mfc=mk[g][1] if g!='med' else 'white',mec=mk[g][1] if g=='med' else 'white',mew=1.2 if g=='med' else .6,zorder=5)
for k,dx,dy in(('mc',1.17,.0),('i',1.2,-.12),('rh',1.0,-.3),('ac',1.0,-.33),('ai',1.0,-.33),('mf',1.2,.02)): b.text(se[k]['area']*dx,se[k]['lim'][1]+dy,k,fontsize=6.8,ha='right' if dx<1 else 'left' if dx>1 else 'center',va='center')
b.set_xscale('log'); b.set_xlim(15,1e4); b.set_ylim(10,18); b.set_xlabel('Field area Ω (square degrees)'); b.set_ylabel('Limiting magnitude m'); b.set_title('(b) Where each clock works',loc='left',fontsize=8.2,fontweight='bold'); a.set_title('(a) Choosing the clocks',loc='left',fontsize=8.2,fontweight='bold',x=.01,pad=2)
h=[plt.Line2D([],[],color='#00b894',lw=1.8,label='4 asteroids, |β| < 5°'),plt.Line2D([],[],color='#00b894',lw=1.8,ls=(0,(4,2)),label='4 asteroids, |β| 20–30°'),plt.Line2D([],[],color='#f47230',lw=1.8,label='3 RR Lyrae, |b| > 15°')]+[plt.Line2D([],[],marker=m,color='none',mfc=c if g!='med' else 'white',mec=c,ms=5,label=l) for g,l in(('fine','≤ 205″/mm series'),('med','205–450″/mm'),('patrol','> 450″/mm')) for m,c in[mk[g]]]
b.legend(handles=h,fontsize=6.3,frameon=True,framealpha=.92,edgecolor='none',loc='upper right',borderpad=.2,handlelength=2,labelspacing=.35)
for t in a.texts:
    s=t.get_text()
    for k,v in json.load(open(S+'/fresh/flowtext.json')).items(): s=s.replace(k,v)
    t.set_text(s)
f.savefig(O+'/flow.pdf'); f.savefig(O+'/flow.png',dpi=190)
