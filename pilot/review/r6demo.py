"""PROTOCOL-review6.md, check 1: the three demonstration plates through the chain of the fifth review, without DASCH positions. usage, in this order:
  r6demo.py setup     folder DATA/rv6/demo, reference stars
  r6demo.py map       own map, filter fit and window -> win.json, band.json   (then: fresh/rndprop.py rv6/demo scan | horizons | refine)
  r6demo.py score     final pipeline and the 95% sets after each clock -> pilot/results/review6/demo.json"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..']; import bdpaths
import json,math,subprocess,numpy as np; D=bdpaths.DATA; B=D+'/rv6/demo'; R='rv6/demo'; VL=dict(i30090=14.0,rh05820=13.7,mc35264=15.5); SIZE=dict(i30090=(8.2,10.1),rh05820=(12.0,11.9),mc35264=(6.4,5.0)); STEP=2.5
def link(a,b):
    if not os.path.lexists(b): os.symlink(a,b)
if __name__=='__main__' and sys.argv[1]=='setup':
    os.makedirs(B+'/show/vec',exist_ok=True); os.makedirs(B+'/fresh/M44',exist_ok=True); link(D+'/bar',B+'/fresh/M44/bar'); P=json.load(open(D+'/show/plates.json')); sc=json.load(open(D+'/fresh/scales.json'))
    for k in('dens','gv'): link(f'{D}/{k}',f'{B}/{k}')
    for k in('plates.json','vars.json','ebvars.json','lc',*VL): link(f'{D}/show/{k}',f'{B}/show/{k}')
    Q=[dict(plate=p,field='M44',ra=P[p][0],dec=P[p][1],date=P[p][2].rstrip('Z'),exptime=P[p][3],lim=float(P[p][4]),w=SIZE[p][0],h=SIZE[p][1],scale=sc[p.rstrip('0123456789')]['asec_mm']) for p in VL]; json.dump(Q,open(B+'/fresh/sample.json','w')); json.dump({},open(B+'/show/band.json','w'))
    import r5stars as S; from concurrent.futures import ThreadPoolExecutor
    J=[(q['plate'],i,q['ra']+gx*q['w']/math.cos(math.radians(q['dec']+gy*q['h'])),q['dec']+gy*q['h']) for q in Q for i,(gx,gy) in enumerate((x,y) for x in S.G for y in S.G)]
    with ThreadPoolExecutor(6) as ex: print('stars per patch',list(ex.map(S.job,J)))
if __name__=='__main__' and sys.argv[1]=='map':
    import r5own as O; from concurrent.futures import ProcessPoolExecutor
    Q=json.load(open(B+'/fresh/sample.json')); W={}; bd={}; JD=lambda y:2451545+(y-2000)*365.25; import r3start as S3,wcsfit as F; sc=json.load(open(D+'/fresh/scales.json'))
    with ProcessPoolExecutor(3) as ex: Z=list(ex.map(O.go,[(R,q,q['scale']) for q in Q])); E=list(ex.map(S3.go,[('demo',q['plate'],B+'/fresh/M44',q['date'],q['scale']) for q in Q]))
    for q,z,(p,e) in zip(Q,Z,E):
        n=e['new']; a,b=n['t']-3*n['sig'],n['t']+3*n['sig']; W[p]=dict(ra=q['ra'],dec=q['dec'],rad=math.hypot(q['w'],q['h'])/2+1.6,vl=VL[p],jd0=JD(a),jd1=JD(b),t=n['t'],sig=n['sig']); bd[p]=z['band']; print(p,'date-free fit %.2f +- %.2f, logged %.2f, window %.1f-%.1f'%(n['t'],n['sig'],e['logged'],a,b),'| filter %.0f +- %.0f nm, %d stars'%(z['band'].get('syn',0),z['band'].get('syn_err',0),z['band']['n']),'| map',{k:round(z[k],2) for k in('patches','stars','rms','apart','apart95') if k in z})
    json.dump(W,open(B+'/show/win.json','w')); os.remove(B+'/show/band.json'); json.dump(bd,open(B+'/show/band.json','w'))
if __name__=='__main__' and sys.argv[1]=='score':
    p=sys.argv[2]; W=json.load(open(B+'/show/win.json'))[p]; V='%.3f'%W['vl']; O=D+'/rv6/demo_out'; subprocess.run([sys.executable,'-W','ignore',H+'/r5owncomb.py',O,R,p,V],check=True,stdout=subprocess.DEVNULL); L=lambda c:json.load(open(f'{O}/demo/lt_blind/{p}{c}.json')); m=L(''); nl=[x for c in('_mirror','_flip','_rot') for x in L(c)['null']]; b=m['both']; ok=b['margin']>=4 and b['nmatch']>=1 and b['peak']>=max(x[0] for x in nl)
    # 95% sets after each clock, as figures/helpers/stageslimit.py does it: equal steps, the star-motion date as a Gaussian prior, Massachusetts, a factor 1e-6 outside the night limits
    s=open(H+'/r5owncomb.py').read(); a="for c_ in('','mirror','flip','rot'):"; assert s.count(a)==1; s=s[:s.index(a)]; g=dict(__name__='x',__file__=H+'/r5owncomb.py'); sys.argv=['r5owncomb.py',O+'_tmp',R,p,V]; exec(compile(s,'r5owncomb.py','exec'),g); u=g['src_']; c="exec(compile(memory(s),KIND+'comb.py','exec'))"; assert u.count(c)==1; h=dict(__name__='x',__file__=H+'/rvcomb.py',POS_=g['POS_'],FNP=g['FNP'],MEM=g['MEM'],memory=g['memory']); sys.argv=['rvcomb.py',O+'_tmp',R,p,V,'lt','blind']; exec(compile(u.split(c)[0],'rvcomb.py','exec'),h); t=g['memory'](h['s']).replace('ST=10/1440.;','ST=%s/1440.;'%STEP); k="out=dict(plate=p,ctl=CT"; assert t.count(k)==1; exec(compile(t[:t.index(k)],'ltcomb.py','exec'),h)
    tf,LV,npul,AG,tru=h['tf'],h['LV'],h['npul'],h['AG'][0],h['tru']; mu=2451545+(W['t']-2000)*365.25; sg=W['sig']*365.25; comb=np.isfinite(AG); S={}; X=-.5*((tf-mu)/sg)**2; dt=STEP/1440
    def width(n,X): w=np.exp(X-X.max()); w/=w.sum(); o=np.argsort(-w); k=o[:np.searchsorted(np.cumsum(w[o]),.95)+1]; S[n]=dict(days=float(len(k)*dt),logged_inside=bool(abs(tf[k]-tru).min()<=dt),gap_min=float(abs(tf[k]-tru).min()*1440),best_minus_log_min=float((tf[int(np.argmax(X))]-tru)*1440))
    width('proper motion',X); X=X+np.where(comb,0,-np.log(1e6)); width('night',X); X=X+LV[:npul].sum(0); width('pulsating',X); X=X+LV[npul:].sum(0); width('variables',X); X=X+np.where(comb,AG,-50.); width('asteroids',X)
    x=np.arange(-120,121)/1440.; s0=h['W'][0]; pk=float(tf[int(np.argmax(X))]); y=np.array([s0.score(pk+q) for q in x]); w=np.exp(y-y.max()); w/=w.sum(); mm=float((w*x).sum()); sd=float(np.sqrt((w*(x-mm)**2).sum()))*1440      # time and error as stageslimit.py gives them: mean and scatter of the asteroid score around the peak
    r=dict(mean_minus_log_min=(pk+mm-tru)*1440,sd_min=sd,plate=p,reported=bool(ok),peak=b['peak'],lead=b['margin'],best_broken=max(x[0] for x in nl),matches=b['matches'][:8],nmatch=b['nmatch'],npred=b['npred'],minus_log_min=b['minus_log']*1440,site=b['site'],years=m['years'],npul=m['npul'],neb=m['neb'],stages=S); f=bdpaths.RESULTS+'/review6/demo_%s.json'%p; os.makedirs(os.path.dirname(f),exist_ok=True); json.dump(r,open(f,'w'),indent=1)
    print(p,'reported' if ok else 'INCONCLUSIVE','lead %.1f, %d of %d asteroids, peak %.1f, best broken %.1f, minus log %+.1f min at the peak, %+.1f +- %.1f min as the mean, site %d, window %.1f yr, %d + %d variables'%(r['lead'],r['nmatch'],r['npred'],r['peak'],r['best_broken'],r['minus_log_min'],r['mean_minus_log_min'],r['sd_min'],r['site'],r['years'],r['npul'],r['neb'])); print('    95%% sets (days): %s'%', '.join('%s %.3g%s'%(n,x['days'],'' if x['logged_inside'] else ' (log outside)') for n,x in S.items()))
