"""The 1926 clock error, star by star, plate by plate, and all together."""
from common import *; import json; from astropy.time import Time; from matplotlib.colors import LinearSegmentedColormap
SH=6.51; H=np.arange(-72,73)/6.; P=json.load(open(S+'/rnd/show/plates.json'))['mf10584']; tru=Time(P[2].rstrip('Z')).jd; rows=[]
for k,g in(('ltp','p'),('lte','e')):
    z=np.load(f'{S}/rnd/show/{k}_mf10584.npz'); info=json.loads(str(z['info'])); j=(tru-float(z['tf0']))*144; i=int(np.floor(j)); w=j-i; L=z['LV'][:,i-72:i+73]*(1-w)+z['LV'][:,i-71:i+74]*w
    for n,l in zip(info,L): rows.append((g,n[0],n[1],l-np.log(np.mean(np.exp(l)))))
s=int(np.argmin(abs(H-SH))); z0=72; say=[r for r in rows if np.ptp(r[3])>1]; quiet=len(rows)-len(say); say.sort(key=lambda r:(r[0]=='e',-(r[3][s]-r[3][z0]))); A=np.array([r[3] for r in say]); npul=sum(r[0]=='p' for r in say)
print('stars',len(rows),'shown',len(say),'pulsating',npul,'| prefer +6.51 over 0: %d, the reverse: %d'%((A[:,s]>A[:,z0]+.5).sum(),(A[:,s]<A[:,z0]-.5).sum()))
f=plt.figure(figsize=(7.2,4.7)); G=f.add_gridspec(2,2,left=.075,right=.985,top=.93,bottom=.095,width_ratios=[1,1.02],height_ratios=[2.6,1],wspace=.27,hspace=.09); a=f.add_subplot(G[0,0]); c=f.add_subplot(G[1,0],sharex=a); R=G[:,1].subgridspec(2,1,hspace=.42); b=f.add_subplot(R[0]); d=f.add_subplot(R[1])
cm=LinearSegmentedColormap.from_list('d',['#b4450c',ORANGE,'#fbd9c6','#ffffff','#c9dff8',BLUE,'#0b3d86']); im=a.imshow(A,aspect='auto',cmap=cm,vmin=-3,vmax=3,extent=(-12.083,12.083,len(A)-.5,-.5),interpolation='nearest')
a.axhline(npul-.5,color=INK,lw=.7); a.set_yticks([]); a.text(-.03,1-npul/2/len(say),f'{npul} pulsating',transform=a.transAxes,rotation=90,ha='right',va='center',fontsize=7.4); a.text(-.03,(len(say)-npul)/2/len(say),f'{len(say)-npul} eclipsing binaries',transform=a.transAxes,rotation=90,ha='right',va='center',fontsize=7.4); a.tick_params(axis='x',labelbottom=False)
for x in(a,c): x.axvline(0,color=INK,lw=.9); x.axvline(SH,color=INK,lw=.9,ls=(0,(4,2)))
a.set_title('(a) One plate, star by star (mf10584)',pad=15); a.text(0,-1.0,'logged',ha='center',va='bottom',fontsize=6.8); a.text(SH,-1.0,'+6.51 h',ha='center',va='bottom',fontsize=6.8)
q=a.inset_axes([.10,1.022,.16,.02]); cb=f.colorbar(im,cax=q,orientation='horizontal'); cb.outline.set_visible(False); q.tick_params(labelsize=5.8,length=0,pad=1); cb.set_ticks([]); a.text(.085,1.032,'against',transform=a.transAxes,ha='right',va='center',fontsize=6.4); a.text(.275,1.032,'for',transform=a.transAxes,ha='left',va='center',fontsize=6.4); q.set_zorder(5)
for g,k,t in(('p',ORANGE,'pulsating'),('e',PURPLE,'eclipsing')): y=np.sum([r[3] for r in rows if r[0]==g],0); c.plot(H,y,color=k,lw=1.8); print(t,'peak %+.2f h, %.1f above the logged time'%(H[int(np.argmax(y))],y.max()-y[z0])); c.text({'p':-11.8,'e':-11.8}[g],{'p':-2,'e':-2}[g],'')
c.set_xlim(-12,12); c.set_xticks([-12,-6,0,6,12]); c.set_xlabel('Hours from the logged time'); c.set_ylabel('Sum, ln L',labelpad=1); c.set_ylim(-52,20); c.legend(handles=[plt.Line2D([],[],color=ORANGE,lw=1.8,label=f"Pulsating stars ({sum(r[0]=='p' for r in rows)})"),plt.Line2D([],[],color=PURPLE,lw=1.8,label=f"Eclipsing binaries ({sum(r[0]=='e' for r in rows)})")],loc='lower left',fontsize=6.4,handlelength=1.4,borderpad=0,labelspacing=.25)
# every plate
Q=json.load(open(DATA+'/plate_shifts_all.json')); J={k:v['jd'] for k,v in json.load(open(DATA+'/plate_shifts_1925_1929.json')).items()}; mf=sorted((int(k[2:]),v) for k,v in J.items() if k[:2]=='mf'); yr=lambda jd:2000+(jd-2451545)/365.25
pt={g:[] for g in('mf before','mf suspect','mf after','ax/a 1926')}
for p,v in Q.items():
    if v['lead']<4 or v['n']<3: continue
    jd=J.get(p) or np.interp(int(p[2:]),*zip(*mf)); pt[v['g']].append((yr(jd),v['best']))
for g,v in pt.items(): v=np.array(v); print(g,len(v),'near 0: %d, near +6.5: %d'%((abs(v[:,1])<1).sum(),(abs(v[:,1]-6.5)<1).sum()))
t0,t1=(yr(Time(x).jd) for x in('1926-04-04','1926-12-15')); b.axvspan(t0,t1,color=ORANGE,alpha=.09,lw=0); b.axhline(SH,color=INK,lw=.8,ls=(0,(4,2))); b.axhline(0,color=INK,lw=.8)
v=np.array(pt['ax/a 1926']); b.plot(v[:,0],v[:,1],'o',ms=3,color='#b0b0b0',mec='white',mew=.3,label=f'A and AX telescopes ({len(v)})')
v=np.array(pt['mf before']+pt['mf after']); b.plot(v[:,0],v[:,1],'o',ms=3.8,color=BLUE,mec='white',mew=.4,label=f'MF telescope ({len(v)})'); v=np.array(pt['mf suspect']); b.plot(v[:,0],v[:,1],'s',ms=3.8,color=ORANGE,mec='white',mew=.4,label=f'MF 10104–11002 ({len(v)})')
m=json.load(open(S+'/tb/show/lt_mf10523.json')); b.plot([yr(m['logged'])],[m['both']['minus_log']*24],'D',ms=6,color=TEAL,mec='white',mew=.8,label='mf10523, from asteroids',zorder=5); print('mf10523 %+.2f h'%(m['both']['minus_log']*24))
b.set_xlim(1925.3,1928.75); b.set_ylim(-12,14.5); b.set_yticks([-12,-6,0,6,12]); b.set_xticks([1926,1927,1928]); b.set_ylabel('Shift it prefers (h)',labelpad=1); b.set_title('(b) Every plate that can tell'); b.legend(loc='lower right',fontsize=6.4,handletextpad=.1,labelspacing=.25,borderpad=0,ncol=2,columnspacing=.8)
b.text(1927.02,SH+.5,'Arequipa minus Bloemfontein',fontsize=6.6,va='bottom')
J1=json.load(open(S+'/mfl/shift_all.json')); E=json.load(open(S+'/eb/shift.json'))
for q,k,lw,ls,t in((J1['ax/a 1926'],'#b0b0b0',1.8,'-','A and AX, same months'),(J1['mf after'],BLUE,1.8,'-','MF, later plates'),(J1['mf suspect'],ORANGE,2.2,'-','MF 10104–11002, pulsating'),(E['mf suspect'],PURPLE,1.8,(0,(5,1.5)),'MF 10104–11002, eclipsing')): d.plot(q['H'],np.array(q['L'])/q['n'],color=k,lw=lw,ls=ls,label=t)
d.axvline(SH,color=INK,lw=.8,ls=(0,(4,2))); d.set_xlim(-12,12); d.set_xticks([-12,-6,0,6,12]); d.set_ylim(-6.6,0); d.set_xlabel('Shift added to the logged time (h)'); d.set_ylabel('ln L per measurement',labelpad=1); d.set_title('(c) All plates together'); d.legend(loc='lower left',fontsize=6.4,labelspacing=.25,borderpad=0,handlelength=2)
save(f,'B_clock_error')
