"""Score the reruns of rvrun.py with the frozen answer rule, beside the saved results. usage: rvscore.py OUT"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json
C3=('mirror','flip','rot'); OUT=sys.argv[1]
def one(f):
    """verdict, logged night first, the run"""
    d=json.load(open(f('')) ); b=d['both']; top=max(x[0] for c in C3 for x in json.load(open(f('_'+c)))['null']); ok=b['margin']>=4 and b['nmatch']>=1 and b['peak']>=top
    return ('right' if abs(b.get('minus_log',99))<=.5 else 'wrong') if ok else 'inconclusive',b.get('rank_log',-9)==0,d
for t,k in(('rnd','lt'),('tb','lt'),('nw','lt'),('tb','tb'),('nw','lp')):
    R=bdpaths.root(t); Q=[q['plate'] for q in json.load(open(R+'/fresh/sample.json'))]; have=lambda f:all(os.path.exists(f(c)) for c in('',)+tuple('_'+c for c in C3))
    old={p:one(lambda c:f'{R}/show/{k}_{p}{c}.json') for p in Q if have(lambda c:f'{R}/show/{k}_{p}{c}.json')}; cnt=lambda D:' '.join('%s %d'%(v,sum(x[0]==v for x in D.values())+(30-len(D) if v=='inconclusive' else 0)) for v in('right','wrong','inconclusive'))
    print(f'{t} {k}: saved        {cnt(old)} | logged night first {sum(x[1] for x in old.values())}')
    for v in sorted(os.listdir(f'{OUT}/{t}')) if os.path.isdir(f'{OUT}/{t}') else []:
        if not v.startswith(k+'_'): continue
        f=lambda p:(lambda c:f'{OUT}/{t}/{v}/{p}{c}.json'); new={p:one(f(p)) for p in Q if have(f(p))}
        if len(new)<len(old): print('   ',v,'only',len(new),'of',len(old),'done'); continue
        ch=[(p,old[p][0]+' -> '+new[p][0],'margin %.1f -> %.1f'%(old[p][2]['both']['margin'],new[p][2]['both']['margin'])) for p in new if new[p][0]!=old[p][0]]; dm=max(((abs(new[p][2]['both']['margin']-old[p][2]['both']['margin']),p) for p in new)); dt=max((abs(new[p][2]['both']['best']-old[p][2]['both']['best'])*1440 for p in new if new[p][0]==old[p][0]=='right'),default=0)
        print(f'    {v:12s} {cnt(new)} | logged night first {sum(x[1] for x in new.values())} | changed {ch} | largest margin change %.2f (%s), largest time change of a right date %.1f min'%(*dm,dt))
