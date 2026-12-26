"""Score PROTOCOL-review8.md, checks 1 to 4, from the runs of r8comb.py. usage: r8score.py"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..']; import bdpaths
import json,collections,numpy as np; from r8stats import base,verdict,N,L,D,C3
V=collections.defaultdict(collections.Counter); ch=collections.defaultdict(list); dl=collections.defaultdict(list); dt=collections.defaultdict(list); I=[]; A=[]; TR=collections.Counter(); SC=[]; bad=[]; NS=collections.Counter(); far=[]
for r in N:
    for q in L(f'{D}/{r}/fresh/sample.json'):
        p=q['plate']; f=f'{D}/rv8/{r}/{p}.json'
        if not os.path.exists(f): [V[m].update(['inconclusive']) for m in('saved','base','exact','near12','near24','blue','all')]; [V[m+' '+N[r]].update(['inconclusive']) for m in('exact','near12','blue','all')]; print('no run',p); continue
        b=base(r,p)['both']; w0=verdict(b,[x[0] for c in C3 for x in base(r,p,c)['null']]); o=L(f); V['saved'][w0]+=1; M=o['modes']
        if abs(M['base']['real']['peak']-b['peak'])>1e-6: bad.append((p,M['base']['real']['peak'],b['peak']))
        for m,x in M.items():
            z=x['real']; w=verdict(z,x['null']); V[m][w]+=1; V[m+' '+N[r]][w]+=1; dl[m].append((z['margin']-b['margin'],p)); NS[m]+=len(x['stars'])
            if w==w0=='right': dt[m].append((abs(z['minus_log']-b['minus_log'])*1440,p))
            if w!=w0: ch[m].append((N[r],p,w0,w,'lead %.1f -> %.1f, peak %.1f, best broken %.1f, matches %d'%(b['margin'],z['margin'],z['peak'],max(x['null']),z['nmatch'])))
        I.append((o['interp'],p)); vl=L(f'{D}/{r}/show/win.json')[p]['vl']; A+=[(v-vl,d,s,e,p,n) for n,v,d,s,e in o.get('at_log',[])]; TR.update(o['training']); B=o['template']; SC.append((p,B)); far+=[c+[p] for c in o.get('closest',[])]
print('base reproduces the saved peaks on all plates' if not bad else ('base DIFFERS',bad[:5]))
s=lambda c:'%d right, %d wrong, %d inconclusive'%(c['right'],c['wrong'],c['inconclusive'])
for m in('saved','base','exact','near12','near24','blue','all'):
    print('%-7s %s'%(m,s(V[m])),end='')
    if m in dl: g=np.array([x[0] for x in dl[m]]); t=np.array([x[0] for x in dt[m]]) if dt[m] else np.zeros(1); print('; lead changes by %.2f in the median, over 1 on %d, largest %+.1f (%s); times of right dates move by %.1f min in the median, at most %.0f (%s); stars used %d'%(np.median(abs(g)),(abs(g)>1).sum(),*max(dl[m],key=lambda x:abs(x[0])),np.median(t),*(max(dt[m]) if dt[m] else (0,'')),NS[m]),end='')
    print(); [print('        ',x) for x in ch[m]]
for m in('exact','near12','blue','all'): print(m,{t:'%d/%d/%d'%tuple(V[m+' '+t][k] for k in('right','wrong','inconclusive')) for t in N.values()})
n=sum(i['n'] for i,_ in I); print('1. interpolation error in the middle of a step, over %d steps of all asteroids in all windows: median of the plate medians %.2f arcsec, of the 99%% points %.2f; share over 1 arcsec %.3f%%, over 2 %.4f%%, over 4 %.5f%%; largest %s'%(n,np.median([i['q'][0] for i,_ in I]),np.median([i['q'][2] for i,_ in I]),*[100*sum(i[k]*i['n'] for i,_ in I)/n for k in('over1','over2','over4')],max((i['q'][3],p) for i,p in I)))
e=np.array([a[3] for a in A]); print('   at the logged times, %d asteroids: error median %.2f, largest %.2f arcsec (%s)'%(len(A),np.median(e),e.max(),max(A,key=lambda a:a[3])[4:])); json.dump(far,open(D+'/rv8/closest.json','w'))
print('2. asteroids at the logged times brighter than V_lim, seen within 12 arcsec, by distance to the nearest detection assigned to a star')
for lo,hi in((0,12),(12,24),(24,48),(48,1e9)):
    for name,c in(('brighter than V_lim',0.),('   more than 1 mag brighter',-1.)):
        k=[a for a in A if a[0]<c and lo<=a[2]<hi]; print('     %3g to %3g arcsec, %-27s %3d of %3d seen%s'%(lo,min(hi,999),name,sum(a[1]<12 for a in k),len(k),' (%.0f%%)'%(100*np.mean([a[1]<12 for a in k])) if k else ''))
t=sum(TR.values()); print('3. training rows (before the other cuts):',{k:'%.1f%%'%(100*v/t) for k,v in TR.items()},t)
