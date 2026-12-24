import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,os,random,glob,numpy as np
S=bdpaths.DATA; f=lambda v:float(v) if v not in('',None) else np.nan; rg=random.Random(20261227); sc={k:v['asec_mm'] for k,v in json.load(open(S+'/fresh/scales.json')).items()}
used={q['plate'] for a in('/fresh/sample.json','/fresh/sample2.json','/rnd/fresh/sample.json','/mf/fresh/sample.json') for q in json.load(open(S+a))}; out=[]; F={}
for r in(S+'/fresh/',S+'/rnd/fresh/'):
    for g in sorted(glob.glob(r+'*/bar/g4.csv')):
        fl=g.split('/')[-3]
        if '_' in fl: F[fl]=r
print(len(F)); E={}
for fl,r in F.items():
    d=f'{S}/w2/fresh/{fl}'; os.makedirs(d+'/bar/tiles',exist_ok=True)
    for a in('bar/g4.csv','bar/tiles.json','web'):
        if not os.path.exists(f'{d}/{a}'): os.symlink(os.path.realpath(r+fl+'/'+a),f'{d}/{a}')
    E[fl]={x['series']+x['platenum'].zfill(5):x for x in csv.DictReader(json.load(open(d+'/web/exps_m44.json'))) if x['expdate'] and x['wcssource']=='imwcs' and x['solnum']=='0' and f(x['limMagAtlas'])>=13 and sc.get(x['series'],999)<=205 and f(x['edgedist'])*10*sc[x['series']]/3600>=1.02}
for g,c in(('Fine deep',lambda x:sc[x['series']]<=110 and f(x['limMagAtlas'])>=15.5),('Shallow',lambda x:f(x['limMagAtlas'])<15.5)):
    fs=sorted(F); rg.shuffle(fs); n=k=0
    while n<16:
        fl=fs[k%len(fs)]; k+=1; L=sorted(p for p in E[fl] if c(E[fl][p]) and p not in used)
        if L: p=rg.choice(L); used.add(p); x=E[fl][p]; n+=1; out.append(dict(plate=p,field=fl,group=g,date=x['expdate'].rstrip('Z'),lim=f(x['limMagAtlas']),scale=round(sc[x['series']]),r=f(x['centerdist'])))
json.dump(out,open(S+'/w2/fresh/sample.json','w'),indent=0)
for o in out: print(*o.values())
