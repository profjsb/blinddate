"""Plate labels (telescope name, class, comment) from Starglass, for held-out checking of the passband fit."""
import bdpaths
import json,csv,subprocess,sys,os,time
from concurrent.futures import ThreadPoolExecutor
S=bdpaths.arg(); os.makedirs(S+'/bar/meta',exist_ok=True)
R=[r for r in csv.DictReader(json.load(open(S+'/web/exps_m44.json'))) if r['medianColortermApass'] and r['series'] in('mc','ma','mb')]
P=sorted({r['series']+r['platenum'].zfill(5) for r in R}|set(json.load(open(S+'/bar/filt.json'))))
def go(p):
    o=f'{S}/bar/meta/{p}.json'
    for k in range(5):
        try: d=json.load(open(o)); assert 'telescope' in d; return p,d.get('class',''),d['telescope'],d.get('plate_comment','')
        except Exception: pass
        subprocess.run(['curl','-s','-m','25',f'https://api.starglass.cfa.harvard.edu/public/plates/p/{p}','-o',o]); time.sleep(.2+k)
    return p,None,'',''
with ThreadPoolExecutor(4) as ex: L=list(ex.map(go,P))
json.dump(L,open(S+'/bar/labels.json','w')); print(len(L),'failed',sum(x[1] is None for x in L))
