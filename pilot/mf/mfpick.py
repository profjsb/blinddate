import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,os,random,numpy as np
S=bdpaths.DATA; f=lambda v:float(v) if v not in('',None) else np.nan; rg=random.Random(20261226); sc={k:v['asec_mm'] for k,v in json.load(open(S+'/fresh/scales.json')).items()}
used={q['plate'] for a in('/fresh/sample.json','/fresh/sample2.json','/rnd/fresh/sample.json') for q in json.load(open(S+a))}; out=[]
for fl in('83_-5','315.22_-13.98','60_0','94.94_20.21','255.12_-42.72','266_-29'):
    r=next(x for x in(S+'/rnd/fresh/',S+'/fresh/') if os.path.exists(x+fl+'/bar/g4.csv')); d=f'{S}/mf/fresh/{fl}'; os.makedirs(d+'/bar/tiles',exist_ok=True)
    for a in('bar/g4.csv','bar/tiles.json','web'):
        if not os.path.exists(f'{d}/{a}'): os.symlink(os.path.realpath(r+fl+'/'+a),f'{d}/{a}')
    E={x['series']+x['platenum'].zfill(5):x for x in csv.DictReader(json.load(open(d+'/web/exps_m44.json'))) if x['expdate'] and x['wcssource']=='imwcs' and x['solnum']=='0' and f(x['limMagAtlas'])>=15.5 and sc.get(x['series'],999)<=205 and f(x['edgedist'])*10*sc[x['series']]/3600>=1.02}
    for g,n,c in(('MF near',3,lambda x:x['series']=='mf' and f(x['centerdist'])<=5),('MF far',3,lambda x:x['series']=='mf' and f(x['centerdist'])>=5.5),('Other far',2,lambda x:x['series']!='mf' and sc[x['series']]>=155 and f(x['centerdist'])>=5)):
        L=sorted(p for p in E if c(E[p]) and p not in used)
        for p in rg.sample(L,min(n,len(L))): out.append(dict(plate=p,field=fl,group=g,date=E[p]['expdate'].rstrip('Z'),lim=f(E[p]['limMagAtlas']),scale=round(sc[E[p]['series']]),r=f(E[p]['centerdist'])))
json.dump(out,open(S+'/mf/fresh/sample.json','w'),indent=0); print(len(out))
for o in out: print(*o.values())
