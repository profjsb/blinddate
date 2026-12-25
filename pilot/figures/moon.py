"""How seldom Harvard exposed near a bright Moon. (a) by distance and phase; (b) by predicted sky brightening and plate depth. Data: pilot/moon/figdata.py"""
from common import *
D=load('moon'); f,(a,b)=plt.subplots(1,2,figsize=(6.6,2.7),sharey=True)
def draw(x,S,key,cols):
    for q,c in zip(S,cols):
        r=np.array(q['r']); X=np.array(q[key]); k=r[:,1]>=3; x.fill_between(X[k],r[k,3],r[k,4],color=c,alpha=.18,lw=0); x.plot(X[k],r[k,2],'-o',color=c,lw=1.8,ms=4.2,mec='white',mew=.6,label=q['label'].replace('-','–'))
    x.axhline(1,color=GRAY,lw=.9,ls=(0,(4,3)),zorder=0); x.set_ylim(0,1.85); x.grid(axis='y',color='#eeeeee',lw=.7); x.set_axisbelow(True)
draw(a,D['sep'],'sep',('#8fbff5','#257de0','#0d3f7d')); draw(b,D['depth'],'dV',('#7fd8c6','#00a084','#004d40'))
b.text(3.96,1.03,'as chance would give',fontsize=6.6,color=TICK,ha='right'); a.axvspan(0,30,color='#f4f4f4',lw=0,zorder=-1); a.text(15,1.81,'within 30°',fontsize=6.6,color=TICK,ha='center',va='top')
a.set_xlim(0,180); a.set_xticks([0,30,60,90,120,150,180]); a.set_xlabel('Distance of the Moon from the field (deg)'); a.set_ylabel('Exposures taken / expected'); a.set_title('(a) Phase and distance')
for x,y,l,h in((68,1.4,'Moon under\nhalf lit','right'),(79,.78,'50–90% lit','left'),(79,.2,'over 90% lit','left')): a.text(x,y,l,fontsize=7.2,ha=h,va='center')
b.set_xlim(0,4); b.set_xlabel('Predicted brightening of the sky (mag)'); b.set_title('(b) Plate depth'); b.tick_params(labelleft=False); b.legend(loc='upper right',title='Limiting magnitude',title_fontsize=7,alignment='left',handlelength=1.4)
f.tight_layout(w_pad=1.2); save(f,'moon')
