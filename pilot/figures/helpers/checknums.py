"""Compare every new or changed number in the reworked paper with the result files."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../..')); import bdpaths
import json,sys,numpy as np
from scipy.stats import fisher_exact
D=bdpaths.PILOT+'/figures/data/'; L=lambda n:json.load(open(D+n+'.json')); S=bdpaths.DATA+'/'
TEX=sys.argv[1] if len(sys.argv)>1 else bdpaths.PAPER+'/blinddate.tex'; t=' '.join(open(TEX).read().split()); bad=0
def ck(name,ok,val,quote=None):
    global bad; q=True if quote is None else ' '.join(quote.split()) in t; bad+=not(ok and q); print(('ok  ' if ok and q else 'BAD '),name,'|',val,'' if q else '| TEXT NOT FOUND: '+quote)

# star motions
g=L('star_motions'); e=lambda k:np.abs([q[2] for q in g[k]])
ck('Barron plates, refit',round(np.median(e('m44')),2)==.34 and (e('m44')<1).sum()==44,(np.median(e('m44')),(e('m44')<1).sum()),r'median absolute error of 0.34\,yr on these 46, and brings 44 of them within a year')
b=np.array([q[1] for q in g['barron']]); ck('Barron, theirs',abs(np.median(abs(b))-2.63)<.01,np.median(abs(b)),r'Theirs was 2.63\,yr')
w=json.load(open(S+'mf/wall_new.json')); w2=json.load(open(S+'w2/wall.json')); fine=lambda v:v['group']=='Fine deep'
a48=np.abs([v['err'] for v in w.values()]); fd=np.abs([v['err'] for v in w2.values() if fine(v)]); sh=np.abs([v['err'] for v in w2.values() if not fine(v)]); al=np.r_[a48,fd,sh]
ck('80 unseen',len(al)==80 and (al<3).sum()==76,(len(al),(al<3).sum()),r'The refit dated all 80, and 76 of them to within 3\,yr')
ck('16 fine deep',round(np.median(fd),2)==.22 and round(fd.max(),1)==.7,(np.median(fd),fd.max()),r'0.22\,yr on the 16 fine and deep plates, where the worst is off by 0.7\,yr')
ck('48 and 16 shallow',round(np.median(a48),1)==1.3 and round(np.median(sh),1)==1.2,(np.median(a48),np.median(sh)),r'It is 1.3\,yr on the 48 coarser plates and 1.2\,yr on the 16 shallow ones')
sc=[v['scale'] for v in w.values()]; ck('scales of the 48',min(sc)>=163 and max(sc)<=179,(min(sc),max(sc)),r'48 deep plates at 163--179\,\asmm')
deep=[v['lim'] for v in w.values()]+[v['lim'] for v in w2.values() if fine(v)]; ck('deep means 15.5, shallow does not',min(deep)>=15.5 and max(v['lim'] for v in w2.values() if not fine(v))<15.5,(min(deep),max(v['lim'] for v in w2.values() if not fine(v))))
ck('scales of the 32',max(v['scale'] for v in w2.values() if fine(v))<=110 and max(v['scale'] for v in w2.values())<=205,(max(v['scale'] for v in w2.values() if fine(v)),max(v['scale'] for v in w2.values())))
n=np.array([[q[1],q[2]] for q in g['shuffled']]); ck('shuffled',len(n)==126 and abs(n[:,1]).min()>41,(len(n),abs(n[:,1]).min()),r'no plate comes within 41\,yr of its logged date'); print('     within 5 yr of 2017.5:',(abs(n.sum(1)-2017.5)<5).sum(),'of',len(n))
x=np.array([[q[1],q[3]] for q in g['scatter']]); f=x[:,0]<=110; ck('99 deep plates',len(x)==99 and f.sum()==28 and round(np.median(x[f,1]),2)==.2 and round(np.median(x[~f,1]),1)==1.2,(len(x),f.sum(),np.median(x[f,1]),np.median(x[~f,1])),r'have a median error of 0.20\,yr (28 plates), and coarser ones 1.2\,yr (71 plates)')

# three plates
T=L('three_plates'); P=('i30090','rh05820','mc35264'); d=lambda p,k,q='days95':T[p]['stages'][k][q]
ck('days after pulsating',[round(d(p,2),1) for p in P]==[108.4,1.8,22.5],[d(p,2) for p in P],r'+ pulsating stars & 108\,d & 1.8\,d & 22\,d')
ck('days after eclipsing',True,[(round(d(p,3),3),round(d(p,3)*1440,1)) for p in P],r'+ eclipsing binaries & 29\,d & 35\,min & 4.2\,d')
ck('minutes after asteroids',[round(d(p,4)*1440) for p in P]==[25,30,15],[d(p,4)*1440 for p in P],r'+ asteroids & 25\,min & 30\,min & 15\,min')
ck('gain from binaries',True,[round(d(p,2)/d(p,3),1) for p in P],'another factor of 4 to 75')
ck('best minus logged, pulsating',True,[round(d(p,2,'best_minus_logged_d'),1) for p in P],r'$-50$ & $+945$ & $+6$')
ck('best minus logged, both',True,[round(d(p,3,'best_minus_logged_d'),3) for p in P],r'$-317$ & $0.0$ & $+13$')
ck('33 nights, 3.5 yr',d('rh05820',2,'nights95')==33,(d('rh05820',2,'nights95'),d('rh05820',2,'span95')/365.25),'33 nights and three and a half years')
ck('10 min',round(d('rh05820',3,'best_minus_logged_d')*1440)==10,d('rh05820',3,'best_minus_logged_d')*1440,r'10\,min from the log')
ck('24 binaries, 13 pulsating',T['rh05820']['neb']==24 and T['rh05820']['npul']==13,(T['rh05820']['neb'],T['rh05820']['npul']),'has 24 usable binaries')
ck('truth inside the 95% set after the variables',all(T[p]['stages'][3]['logged_inside95'] for p in P),'',r'in the 95\% set for all three plates')
ck('final times',True,[(round(T[p]['final'],1),round(T[p]['final_sd'],1)) for p in P],r'$+10\pm6$ & $-4\pm16$ & $-5\pm13$')
A=L('asteroid_times'); z=np.array([(a['minutes'],r['exposure']/2) for r in A for a in r['ast']]); inside=(abs(z[:,0])<=z[:,1]).sum()
ck('asteroids alone',len(z)==114 and len(A)==49 and inside==111 and sum(r['test']>0 for r in A)==46,(len(z),len(A),np.median(abs(z[:,0])),inside),r'The 114 readings differ from the log by 4.6\,min in the median, and 111 of them')

# random tests
R=L('random_tests'); O=R['plates']; c=lambda T_:tuple(sum(q['test'] in T_ and q['outcome']==o for q in O) for o in('right','wrong','none'))
ck('test 1, full method',c((1,))==(13,1,16),c((1,)),r'full method, afterwards & 13 & 1 & 16'); ck('test 2, full method',c((2,))==(15,0,15),c((2,)),r'full method, afterwards & 15 & 0 & 15'); ck('test 3',c((3,))==(18,0,11),(c((3,)),'one more plate has no star-motion date'))
s=lambda k,T_=(1,2,3),v=(0,999):[q for q in O if min(q['seen'],2)==k and q['test'] in T_ and v[0]<=q['npul']+q['neb']<v[1]]; r=lambda q:sum(o['outcome']=='right' for o in q)
ck('by asteroids seen',[len(s(k)) for k in(0,1,2)]==[26,24,39] and [r(s(k)) for k in(0,1,2)]==[0,10,36],[(len(s(k)),r(s(k))) for k in(0,1,2)],'Of the 24 plates with one, 10 got the right night and 1 a wrong one. Of the 39 with two or more, 36')
ck('third test by asteroids seen',[(len(s(k,(3,))),r(s(k,(3,)))) for k in(0,1,2)]==[(7,0),(6,2),(16,16)],'','none of 7, 2 of 6, and 16 of 16')
hi,lo=s(1,v=(20,999)),s(1,v=(0,20)); ck('one asteroid, by variables',(r(hi),len(hi),r(lo),len(lo))==(6,10,4,14),'Fisher p = %.3f'%fisher_exact([[6,4],[4,10]])[1],'6 of 10 such plates got the right night, against 4 of 14')
ex=lambda T_:np.array([float(v) for q in T_ for v in R['expected'][{1:'rnd',2:'tb',3:'nw'}[q]].values()]); see=lambda T_:sum(q['seen'] for q in O if q['test'] in T_)
rate=lambda T_:(r(s(1,T_))/len(s(1,T_)),r(s(2,T_))/len(s(2,T_)),see(T_)/ex(T_).sum())
def ch(l,q): l=l*q[2]; return q[0]*l*np.exp(-l)+q[1]*(1-np.exp(-l)*(1+l))
p=ch(ex((3,)),rate((1,2))); ck('seen per expected',round(rate((1,2,3))[2],2)==.82,rate((1,2,3)),'showed 0.82 as many as that count predicts'); ck('test 3 predicted from tests 1 and 2',round(p.sum(),1)==12.0 and round(np.sqrt((p*(1-p)).sum()),1)==2.6,(p.sum(),np.sqrt((p*(1-p)).sum())),r'$12.0\pm2.6$ right nights in the third, and there were 18')
dn=L('density'); M=np.array(dn['M']); m=np.linspace(10,20,2001)
def dens(m,i): y=np.array(dn['ast'][i]); k=y>1e-6; q=np.polyfit(M[k][:5],np.log10(y[k][:5]),1); return 10**np.where(m<M[k][0],np.polyval(q,m),np.interp(m,M[k],np.log10(y[k])))
at=lambda a,v,q=rate((1,2,3)),i=0:float(np.interp(v,ch(a*dens(m-1.9,i),q),m))
ck('even chance',True,(round(at(30,.5),2),round(at(520,.5),2)),'has an even chance at a limiting magnitude of about 16.5, and a'); ck('80% chance',True,(round(at(30,.8),2),round(at(520,.8),2)),'they need about 17.4 and 13.8'); ck('two magnitudes deeper',True,(round(at(30,.5,i=4)-at(30,.5),2),round(at(520,.5,i=4)-at(520,.5),2)),'about two magnitudes deeper')
ck('third test against the first two',True,[round(at(a,.5,rate((1,2)))-at(a,.5,rate((3,))),2) for a in(30,64,144,520)],r'0.4--0.7\,mag lower'); ck('densities',True,(dens(np.array([14.,16,17]),0).round(3),(dens(np.array([14.,16,17]),0)/dens(np.array([14.,16,17]),4)).round(1)),'0.04 per square degree brighter than magnitude 14, 0.2 at 16, and 0.6 at 17')

# clock error
E=L('log_error'); H=np.array(E['hours']); at0=lambda y:float(np.interp(6.51,H,y)-np.interp(0,H,y)); Q=np.array([q[3] for q in E['stars'] if q[0]=='e']).sum(0)
ck('mf10584, eclipsing binaries',round(at0(Q))==42,(at0(Q),sum(q[0]=='e' for q in E['stars'])),'(23 by 42 once'); Q=np.array([q[3] for q in E['stars'] if q[0]=='p']).sum(0); print('     pulsating stars',at0(Q))
pl=[(v['group']=='mf suspect',v['best']) for v in E['plates'].values() if v['lead']>=4 and v['n']>=3]; run=[q for k,q in pl if k]; oth=[q for k,q in pl if not k]; k=(len(run),sum(abs(q-6.5)<1 for q in run),len(oth),sum(abs(q)<1 for q in oth))
ck('plate by plate',k==(38,36,218,214),k,r'Of the 38 plates of the run that can tell, 36 prefer'); print('     the other two in the run:',[q for q in run if abs(q-6.5)>=1])
print('problems:',bad)
