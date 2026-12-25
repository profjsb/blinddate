"""How much depth does moonlight cost? Limiting magnitude against predicted sky brightening, at fixed series and exposure time (within series and year). usage: depth.py"""
import moonlib as L,bdpaths,numpy as np
z=np.load(bdpaths.DATA+'/moon_habits.npz'); s=(z['sca']<=450)&np.isfinite(z['lim'])&(z['ex']>0); ser=z['ser'][s]; y=z['lim'][s]; dv=z['dV'][s][:,14]; le=np.log10(z['ex'][s]); yr=np.floor((z['jd'][s]-2415020)/365.25/3).astype(int); r=np.full(len(y),np.nan)
for q in set(ser):
    m=ser==q
    for e in range(-2,8):
        k=m&(np.floor(le*3)==e)
        for t in set(yr[k]):
            j=k&(yr==t); d=j&(dv<=0)
            if d.sum()>=5: r[j]=y[j]-np.median(y[d])
g=np.isfinite(r); print(g.sum(),'plates with at least five dark-sky plates of the same series, exposure and three years'); rg=np.random.default_rng(1)
for a,b in((-1,0),(0,.5),(.5,1),(1,1.5),(1.5,2),(2,2.5),(2.5,3),(3,9)):
    j=np.where(g&(dv>a)&(dv<=b))[0]; print('brightening %4.1f-%.1f mag: %5d plates, change in limit %+.2f +- %.2f, exposure time median %.0f min'%(max(a,0),b,len(j),np.median(r[j]),np.std([np.median(r[rg.choice(j,len(j))]) for _ in range(200)]),np.median(10**le[j])))
print('scatter among dark-sky plates %.2f mag'%(1.4826*np.median(abs(r[g&(dv<=0)]))))
