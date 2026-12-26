"""Filtered plates among the training plates of the variable-star templates (PROTOCOL-review8.md, check 3).
table()  collects the color term of every plate in DASCH's exposure lists on disk -> DATA/rv8/color.json
blue(x)  whether a light-curve row may be used: its plate's color term is not below CUT; if the plate has none, not more than SHARE of the plates of its series are filtered
patch(m, source)  adds that condition to ltpuls.py or lteb.py, and keeps each star's template scatter in LOG.   usage: r8blue.py   (makes the table and prints the counts)"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,glob,collections,statistics
CUT=0.; SHARE=.05; SHIFT=.61; TAB=bdpaths.DATA+'/rv8/color.json'; DAMON=('dny','dsy','dnr','dsr'); _T={}; LOG={}; ON=True; COUNT=collections.Counter()
def term(r):
    """color term on the scale of DASCH's ATLAS calibration; a plate with only the APASS one is shifted by the median difference of the 130,886 plates with both"""
    a,b=r.get('medianColortermAtlas'),r.get('medianColortermApass'); return float(a) if a else float(b)+SHIFT if b else None
def series_share(P):
    """share of filtered plates in each series, from the plates with a color term"""
    S=collections.defaultdict(list); [S[k.rstrip('0123456789')].append(v<CUT) for k,v in P.items()]; return {k:sum(v)/len(v) for k,v in S.items()}
def table():
    D=bdpaths.DATA; E=collections.defaultdict(list); src=collections.Counter()
    for f in glob.glob(D+'/*/exps/*.json')+glob.glob(D+'/ff/*_*.json')+glob.glob(D+'/web/e*.json'):
        try: R=list(csv.DictReader(json.load(open(f))))
        except Exception: continue
        for r in R:
            c=term(r)
            if c is not None and r.get('series') and r.get('platenum'): E[f"{r['series']}{int(r['platenum'])}"].append(c); src['atlas' if r.get('medianColortermAtlas') else 'apass, shifted']+=1
    P={k:statistics.median(v) for k,v in E.items()}; os.makedirs(D+'/rv8',exist_ok=True); json.dump(dict(plate=P,series=series_share(P)),open(TAB,'w')); return P,src
def kind(x):
    if not _T: _T.update(json.load(open(TAB)))
    c=_T['plate'].get(f"{x['series']}{int(x['plate_number'])}"); return ('filtered' if c<CUT else 'blue') if c is not None else 'no term'
def blue(x):
    k=kind(x); COUNT[k]+=1
    return (k=='blue' or (k=='no term' and _T['series'].get(x['series'],0.)<=SHARE)) if ON else True
def patch(m,s):
    def sub(a,b):
        nonlocal s; assert s.count(a)==1,(m,a,s.count(a)); s=s.replace(a,b)
    if m=='ltpuls':
        sub("r=[x for x in r if x['series'] not in NONBLUE]","r=[x for x in r if x['series'] not in NONBLUE and B8.blue(x)]"); sub("out[v['name']]=(np.log(l),v['type'])","B8.LOG[v['name']]=(float(sd),int(g.sum()),float(amp)); out[v['name']]=(np.log(l),v['type'])")
    else:
        sub("r=[x for x in r if x['series'] not in vc.NONBLUE and","r=[x for x in r if x['series'] not in vc.NONBLUE and B8.blue(x) and"); sub("out[v['name']]=(np.log(l),v['type'])","B8.LOG[v['name']]=(float(sd),int(g.sum()),float(amp)); out[v['name']]=(np.log(l),v['type'])")
    return 'import r8blue as B8\n'+s
if __name__=='__main__':
    P,src=table(); S=series_share(P); n=collections.Counter(k.rstrip('0123456789') for k in P); print(len(P),'plates with a color term',dict(src)); print('filtered (below %g): %d, of them Damon yellow or red %d'%(CUT,sum(v<CUT for v in P.values()),sum(v<CUT and k.startswith(DAMON) for k,v in P.items())))
    print('series with filtered plates (share, plates with a term):',{k:(round(v,3),n[k]) for k,v in sorted(S.items(),key=lambda q:-q[1]) if v>0})
