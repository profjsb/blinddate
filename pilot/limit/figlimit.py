"""Paper figure: DASCH magnitude error against how far a star is above the plate limit, by plate scale. usage: figlimit.py S OUT"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S,O=bdpaths.root(sys.argv[1]),sys.argv[2]; z=np.load(S+'/eb/satlim.npz',allow_pickle=True); d,r,sc=z['d'],z['r'],z['sc']; B=np.r_[np.arange(0,6,1.),np.arange(6,9.1,.5),10.]
plt.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.edgecolor':'#999999','text.color':'#191919','xtick.color':'#666666','ytick.color':'#666666'})
f,ax=plt.subplots(2,1,figsize=(3.4,3.7),sharex=True); C=[('up to 110″/mm',sc<=110,'#257de0','o'),('110–205″/mm',(sc>110)&(sc<=205),'#f47230','s'),('205–450″/mm',(sc>205)&(sc<=450),'#00b796','D')]
for n,k,c,m in C:
    x=[];y=[];w=[]
    for a,b in zip(B[:-1],B[1:]):
        q=k&(d>=a)&(d<b)
        if q.sum()>=50: x.append(np.median(d[q])); y.append(np.median(r[q])); w.append(100*(r[q]>.5).mean())
    ax[0].plot(x,y,color=c,lw=1.6,marker=m,ms=4,mec='white',mew=.5,label=n); ax[1].plot(x,w,color=c,lw=1.6,marker=m,ms=4,mec='white',mew=.5)
for a in ax: a.axvspan(6,10,color='#f2f2f2',zorder=0); a.axvline(6,color='#666666',lw=1,ls='--')
ax[0].axhline(0,color='#c4c4c4',lw=.8,zorder=1); ax[0].set_ylabel('Median error (mag)'); ax[1].set_ylabel('Over 0.5 mag too faint (%)'); ax[1].set_xlabel('Star brighter than the plate limit by (mag)'); ax[0].legend(frameon=False,fontsize=7,loc='upper left',handlelength=1.6); ax[0].text(9.9,.04,'not used',ha='right',va='bottom',fontsize=7.4,color='#666666'); ax[1].set_xlim(0,10); ax[1].set_ylim(0,100)
f.tight_layout(h_pad=.8); f.savefig(O+'/limit.pdf'); f.savefig(O+'/limit.png',dpi=200)
