"""Draw the filter test of PROTOCOL-review.md, part A, and fetch its star tiles into DATA/ff. usage: ffpick.py [workers]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,random,subprocess,time,collections
from concurrent.futures import ThreadPoolExecutor
S=bdpaths.DATA; O=S+'/ff'; os.makedirs(O,exist_ok=True); COL={'dnb':'blue','dsb':'blue','dny':'yellow','dsy':'yellow','dnr':'red','dsr':'red'}; SC=580.
if not os.path.exists(O+'/sample.json'):
    rg=random.Random(20270115); sc=json.load(open(S+'/fresh/scales.json')); print({k:sc.get(k,{}).get('asec_mm') for k in COL}); E=collections.defaultdict(lambda:collections.defaultdict(list))
    for t in('rnd','tb','nw'):
        for f in sorted({q['field'] for q in json.load(open(f'{S}/{t}/fresh/sample.json'))}):
            for x in csv.DictReader(json.load(open(f'{S}/{t}/exps/{f}.json'))):
                if x['series'] in COL and x['solnum']=='0' and x['wcssource']=='imwcs' and x['limMagAtlas'] and x['expdate'] and float(x['edgedist'])*10*(sc.get(x['series'],{}).get('asec_mm') or SC)/3600>1.02: E[COL[x['series']]][t,f].append((x['series']+x['platenum'].zfill(5),x['limMagAtlas'],x['medianColortermAtlas'],x['expdate'][:10]))
    out=[]
    for c in('blue','yellow','red'):
        fl=sorted(E[c]); print(c,'fields',len(fl),'plates',sum(map(len,E[c].values())))
        for t,f in rg.sample(fl,20): p,l,k,d=rg.choice(sorted(E[c][t,f])); out.append(dict(plate=p,color=c,test=t,field=f,lim=float(l),colorterm=float(k) if k else None,date=d))
    json.dump(out,open(O+'/sample.json','w'),indent=0)
Q=json.load(open(O+'/sample.json')); order=sorted(range(36),key=lambda k:max(abs(k//6-2.5),abs(k%6-2.5)))[:16]
def ok(o):
    try: return isinstance(json.load(open(o)),list)
    except Exception: return False
def go(a):
    q,i=a; d=f"{O}/{q['field']}/bar/tiles"; os.makedirs(d,exist_ok=True); o=f"{d}/{q['plate']}_{i}.json"
    if ok(o): return 1
    T=json.load(open(f"{S}/{q['test']}/fresh/{q['field']}/bar/tiles.json"))
    for k in range(6):
        subprocess.run(['curl','-s','-m','40','-X','POST','https://api.starglass.cfa.harvard.edu/public/dasch/dr7/platephot','-H','content-type: application/json','-d',json.dumps(dict(plate_id=q['plate'],solution_number=0,refcat='atlas',center_ra_deg=T[i][0],center_dec_deg=T[i][1])),'-o',o])
        if ok(o): return 1
        time.sleep(1+2*k)
    return 0
t=time.time(); J=[(q,i) for i in order for q in Q]
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 6) as ex: r=list(ex.map(go,J))
for q in Q:
    for n in('tiles.json','gspc.csv'):
        l=f"{O}/{q['field']}/bar/{n}"
        if not os.path.lexists(l): os.symlink(f"{S}/{q['test']}/fresh/{q['field']}/bar/{n}",l)
print('tiles',sum(r),'of',len(J),round(time.time()-t),'s')
