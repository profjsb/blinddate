"""Draw the 50 fresh plates by the rules in PROTOCOL.md, and lay out one data folder per field for the unmodified model code."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,glob,random,sys,os,math
S=bdpaths.arg(); sc=json.load(open(S+'/fresh/scales.json')); rg=random.Random(20261224)
grp=lambda s:'fine' if s<=205 else 'medium' if s<=450 else 'patrol'
E={'fine':{},'medium':{},'patrol':{}}
for f in sorted(glob.glob(S+'/web/e_*.json')):
    n=f.split('/')[-1][2:-5]
    if n in('0_-60','130.1_19.67'): continue
    d=f'{S}/fresh/{n}'; os.makedirs(d+'/bar/tiles',exist_ok=True); os.makedirs(d+'/web',exist_ok=True)
    if not os.path.exists(d+'/web/exps_m44.json'): os.symlink(f,d+'/web/exps_m44.json')   # file name the model code expects
    ra,de=map(float,n.split('_')); c=math.cos(math.radians(de)); json.dump([(ra+(i-2.5)*.34/c,de+(j-2.5)*.34) for i in range(6) for j in range(6)],open(d+'/bar/tiles.json','w'))
    for r in csv.DictReader(json.load(open(f))):
        s=sc.get(r['series'])
        if not s or r['wcssource']!='imwcs' or r['solnum']!='0' or not r['expdate'] or not r['limMagAtlas'] or float(r['limMagAtlas'])<13: continue
        if float(r['edgedist'])*10*s['asec_mm']/3600<1.02: continue
        E[grp(s['asec_mm'])].setdefault(n,{})[r['series']+r['platenum'].zfill(5)]=(r['expdate'].rstrip('Z'),float(r['limMagAtlas']),r['series'])
out=[]; old={q['plate'] for q in json.load(open(S+'/fresh/sample.json'))}
for g,N in(('fine',30),):
    fs=sorted(E[g]); rg.shuffle(fs); print(g,'eligible',sum(len(v) for v in E[g].values()),'fields',len(fs)); k=0
    while sum(o['group']==g for o in out)<N:
        f=fs[k%len(fs)]; k+=1; c=sorted(set(E[g][f])-{o['plate'] for o in out}-old)
        if c: p=rg.choice(c); d=E[g][f][p]; out.append(dict(plate=p,field=f,group=g,date=d[0],lim=d[1],scale=round(sc[d[2]]['asec_mm'])))
json.dump(out,open(S+'/fresh/sample2.json','w'),indent=0)
for o in out: print(*o.values())
