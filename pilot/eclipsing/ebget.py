"""Eclipsing binaries (VSX types EA, EB, EW) in each plate field of the paper, one box query per centre, into eb/cat/. Also delta Scuti stars with a period and |amplitude| usable, for checking the density curve. Never touches dens/. usage: ebget.py"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,subprocess,os,time,sys
from concurrent.futures import ThreadPoolExecutor
S=bdpaths.DATA; J={}
for R in('rnd','tb'):
    for q in json.load(open(f'{S}/{R}/fresh/sample.json')): J[(round(q['ra'],2),round(q['dec'],2))]=max(J.get((round(q['ra'],2),round(q['dec'],2)),0),q['w']+.2,q['h']+.2)
for p,v in json.load(open(S+'/show/plates.json')).items(): J[(round(v[0],2),round(v[1],2))]=12.4
def go(a):
    (ra,de),w=a; o=f'{S}/eb/cat/{ra}_{de}.tsv'
    for k in range(5):
        if os.path.exists(o) and '#INFO' in open(o,errors='ignore').read() or os.path.exists(o) and open(o,errors='ignore').read().rstrip().endswith('#END#'): break
        c=['curl','-s','-L','-m','50','-G','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv']
        for q in('-source=B/vsx/vsx','Type=E*','Period=>0','max=<17.5',f'-c={ra} {de:+}',f'-c.bd={w}','-out=OID,Name,Type,max,min,l_min,f_min,Period,Epoch,RAJ2000,DEJ2000','-out.max=100000'): c+=['--data-urlencode',q]
        subprocess.run(c+['-o',o]); time.sleep(.5+k)
        if os.path.exists(o) and open(o,errors='ignore').read().count('\n')>10: break
    n=sum(l.lstrip()[:1].isdigit() for l in open(o,errors='ignore')); return ra,de,round(w,1),n
t=time.time()
with ThreadPoolExecutor(6) as ex: Z=list(ex.map(go,J.items()))
print(len(Z),'fields',round(time.time()-t),'s'); print([z for z in Z if z[3]==0]); print('stars',sum(z[3] for z in Z),'largest',max(z[3] for z in Z))
