"""Look up the Moon at the leading dates of the saved blind reruns: which ties could it break? (No rerun; leading dates only.) usage: quick.py"""
import moonlib as L,bdpaths,json,os,numpy as np
SC=json.load(open(os.path.dirname(os.path.abspath(__file__))+'/moonscore.json')); S=[(42.4,-71.3),(-16.4,-71.5),(-29.0,26.4)]; D=bdpaths.DATA; n=0
for r in('rnd','tb','nw','na'):
    for q in json.load(open(f'{D}/{r}/fresh/sample.json')):
        p=q['plate']; f=lambda c:f'{D}/rv/{r}/lt_blind/{p}{c}.json'
        if not os.path.exists(f('')): continue
        d=json.load(open(f(''))); b=d['both']; top=max(x[0] for c in('_mirror','_flip','_rot') for x in json.load(open(f(c)))['null']); ok=b['margin']>=4 and b['nmatch']>=1 and b['peak']>=top; u=[np.interp(np.clip(q['lim'],13,17),SC['lim'],v) for v in SC['u']]; o=[]; k=b.get('rank_log',-9)
        for i,(s,t,w) in enumerate(b['top']): m=L.state(np.array([t]),q['ra'],q['dec'],S[w]); o.append((s,max(float(np.interp(m['dV'][0],SC['dV'],u)),SC['floor']),float(m['sep'][0]),float(m['ill'][0]),float(m['malt'][0]),i==k))
        if ok or k<0 or k>=len(o): continue
        n+=1; true=o[k]; riv=[x for x in o if not x[5]]; new=true[0]+true[1]-max(x[0]+x[1] for x in riv); old=true[0]-max(x[0] for x in riv); fl='  <-- would lead by 4' if new>=4 and old<4 else ('  <-- changes by over 1' if abs(new-old)>1 else '')
        print(f"{r:3s} {p:8s} lim {q['lim']:.1f} true night rank {k} lead over best rival {old:6.1f} -> {new:6.1f} | Moon score of true night {true[1]:5.2f}, of rivals "+' '.join('%.1f'%x[1] for x in riv[:5])+fl)
print(n,'inconclusive plates with the true night among the leading eight')
