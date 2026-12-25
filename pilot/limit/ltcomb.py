"""tbcomb.py with eclipsing binaries added (PROTOCOL-eclipsing.md); writes eb_*.json, leaves tb_*.json alone.
Tie-breaker: asteroid score + variable-star score at every time the night comb allows. The asteroid part is rndmatch.py's own code and the
variable part is varclock2.py's, for the filter fitted to the plate. The logged date is used only for the scoring fields (and to drop the plate's own night from the light curves).
usage: tbcomb.py R plate Vlim [-ctl mirror|flip|rot]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,time,os,numpy as np
_t0=time.time(); R0,p=bdpaths.root(sys.argv[1]),sys.argv[2]; CT=sys.argv[sys.argv.index('-ctl')+1] if '-ctl' in sys.argv else ''
src=open(bdpaths.code('rndmatch.py')).read().split("cand=[]; mean=[]")[0]; exec(src)
import ltpuls
BD=json.load(open(R0+'/show/band.json')).get(p,{}); lam=BD.get('syn',430.); lam=lam if BD.get('syn_err',99)<30 else 430.      # filter first; a poorly measured one is taken as blue, the archive's usual plate
ST=10/1440.; tf=np.arange(tg[0]+ST,tg[-1]-ST,ST); vf=f'{R0}/show/ltp_{p}.npz'      # fine grid; the variable score is shared by the controls
if os.path.exists(vf): z=np.load(vf); LV=z['LV']; info=json.loads(str(z['info']))
else:
    o=ltpuls.clock(R0,p,tf,lam=lam,verbose=False); info=[(n,t,round(float(l.max()-l.mean()),2)) for n,(l,t) in o.items()]; LV=np.array([l-l.max() for l,_ in o.values()],'f4') if o else np.zeros((0,len(tf)),'f4'); np.savez(vf,LV=LV,info=json.dumps(info),tf0=tf[0])
ef=f'{R0}/show/lte_{p}.npz'; npul=len(info)
if os.path.exists(ef): z=np.load(ef); LE=z['LV']; ie=json.loads(str(z['info']))
else:
    import lteb; o=lteb.clock(R0,p,tf,lam); ie=[(n,t,round(float(l.max()-l.mean()),2)) for n,(l,t) in o.items()]; LE=np.array([l-l.max() for l,_ in o.values()],'f4') if o else np.zeros((0,len(tf)),'f4'); np.savez(ef,LV=LE,info=json.dumps(ie),tf0=tf[0])
VP=LV.sum(0,dtype=float); VE=LE.sum(0,dtype=float); LV=np.concatenate([LV,LE]); info=info+ie
VL=LV.sum(0,dtype=float); W=[Site(*q) for q in SITES]; tru=Time(P[2].rstrip('Z')).jd; inw=bool(tf[0]<=tru<=tf[-1])
def agrid(s):
    """asteroid score on the fine grid (nan where the comb forbids)"""
    ok=s.ok(tf); A_=np.where(ok,0.,np.nan); i=np.where(ok)[0]; k=np.minimum(((tf[i]-tg[0])/.125).astype(int),len(tg)-2); f=(tf[i]-tg[k])/.125; n=s.st[k+1]-s.st[k]; e=np.repeat(np.arange(len(i)),n)
    if len(e):
        off=np.arange(len(e))-np.repeat(np.cumsum(n)-n,n); g=s.st[k][e]+off; x=s.x[g]*(1-f[e])+s.X[g]*f[e]; y=s.y[g]*(1-f[e])+s.Y[g]*f[e]; d,_=tr.query(np.c_[x,y],distance_upper_bound=40); d=np.minimum(d,40); pd=s.pd[g]
        A_[i]=np.bincount(e,np.log1p(-pd+pd*np.exp(-.5*(d/SIG)**2)/(2*np.pi*SIG**2*rho)),minlength=len(i))
    return A_
AG=np.array([agrid(s) for s in W]); ANY=np.isfinite(AG).any(0)
def nights(S,n):
    """best n dates more than 0.25 d apart from a [site,time] score"""
    b=np.nanmax(np.where(np.isfinite(S),S,-1e9),0); o=[]; b=b.copy(); m=int(.25/ST)
    for _ in range(n):
        j=int(np.argmax(b));
        if b[j]<-1e8: break
        o.append(j); b[max(0,j-m):j+m+1]=-1e9
    return o
def solve(VV,full=True):
    S=AG+VV; c=[]
    for j in nights(S,25):
        for n,s in enumerate(W):
            if not np.isfinite(S[n,j]) or S[n,j]<np.nanmax(S[:,j])-3: continue
            tt=tf[j]+np.arange(-12,13)/1440.; tt=tt[s.ok(tt)&(tt>tf[0])&(tt<tf[-1])]
            if not len(tt): continue
            ss=np.array([s.score(t) for t in tt])+np.interp(tt,tf,VV); q=int(np.argmax(ss)); c.append((float(ss[q]),float(tt[q]),n))
    c.sort(reverse=True); top=[]
    for q in c:
        if all(abs(q[1]-t[1])>.25 for t in top): top.append(q)
    b=top[0]; F=W[b[2]].score(b[1],True)[1]; ex=np.where(np.isfinite(S),S,-1e9).max(0); mx=ex.max(); w=np.exp(ex-mx); near=abs(tf-b[1])<.25; r=dict(peak=b[0],margin=b[0]-(top[1][0] if len(top)>1 else -99),pnight=float(w[near].sum()/w.sum()),best=b[1],site=b[2],nmatch=sum(x[2]<TOL for x in F),npred=len(F),ast=float(W[b[2]].score(b[1])),var=float(np.interp(b[1],tf,VV)))
    if full: r.update(matches=F,top=top[:8])
    if inw:
        r['minus_log']=b[1]-tru; g=abs(tf-tru)<.5; r['rank_log']=next((i for i,t in enumerate(top) if abs(t[1]-tru)<.5),-1); r['best_that_night']=float(ex[g].max()) if (ex[g]>-1e8).any() else None
    return r
out=dict(plate=p,ctl=CT,lam=lam,nvar=len(info),vars=info,years=float((tf[-1]-tf[0])/365.25),logged=tru,log_in_window=inw,ast_only=solve(np.zeros(len(tf))),both=solve(VL),npul=npul,neb=len(ie),ast_eb=solve(VE) if not CT else None,ast_pul=solve(VP) if not CT else None)
if inw:
    j=int(np.argmin(abs(tf-tru))); vv=VL[ANY]; out.update(var_at_log=float(np.interp(tru,tf,VL)),var_frac_better=float(np.mean(vv>np.interp(tru,tf,VL))),ast_at_log=float(np.nanmax(AG[:,max(0,j-2):j+3])) if np.isfinite(AG[:,max(0,j-2):j+3]).any() else None)
# broken variables: every star's score curve slid by its own random time, so no date can suit them all except by chance
rg=np.random.default_rng(sum(map(ord,p+CT))); lo=int(20/ST)
def broken(): return np.sum([np.roll(l,int(rg.integers(lo,max(lo+1,len(tf)-lo)))) for l in LV],axis=0) if len(LV) else np.zeros(len(tf))
if CT: out['null']=[(r['peak'],r['margin'],r['nmatch'],r['var']) for r in (solve(broken(),False) for _ in range(5))]      # both clocks broken
else:
    out['null_var']=[(r['peak'],r['margin'],r['nmatch'],r['var']) for r in (solve(broken(),False) for _ in range(5))]        # real asteroids, broken variables
    A0=AG; AG=np.where(np.isfinite(AG),0.,np.nan); S_=np.nanmax(np.where(np.isfinite(AG),VL,-1e9),0); q=nights(AG+VL,3); d=tf[q[0]]-tru
    w=np.exp(S_-S_.max()); near=abs(tf-tf[q[0]])<.25; out['var_only']=dict(peak=float(S_[q[0]]),margin=float(S_[q[0]]-S_[q[1]]),pnight=float(w[near].sum()/w.sum()),best=float(tf[q[0]]),minus_log=float(d))
    nv=[]
    for _ in range(15):
        b=broken(); S_=np.where(ANY,b,-1e9); q=nights(AG+b,2); nv.append((float(S_[q[0]]),float(S_[q[0]]-S_[q[1]])))
    out['null_var_only']=nv; AG=A0
json.dump(out,open(f'{R0}/show/lt_{p}{"_"+CT if CT else ""}.json','w'))
f=lambda r:'peak %6.1f margin %5.1f pn %.3f match %d/%d'%(r['peak'],r['margin'],r['pnight'],r['nmatch'],r['npred'])+(' -log %+10.3f rank %d'%(r['minus_log'],r['rank_log']) if inw else ' log outside')
print(p,CT or 'real','%.1f yr'%out['years'],'nvar',len(info),'| ast',f(out['ast_only']),'| both',f(out['both']),'| var only %s'%(' '.join('%.3g'%out['var_only'][k] for k in('peak','margin','minus_log')) if 'var_only' in out else ''),'| null peaks',[round(x[0],1) for x in out.get('null',out.get('null_var'))],'| var frac better than log %.3f'%out.get('var_frac_better',-1),round(time.time()-_t0),'s')
