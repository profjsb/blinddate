"""Fetch everything for the sample of PROTOCOL-review.md, part C (after napick.py) into DATA/na, with the project's own scripts and archive functions. Resumable.
usage: nafetch.py sky|stars|catalogs     sky: plate detections; stars: Gaia; catalogs: variables, eclipsing binaries and their light curves"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,shutil,subprocess,time; from concurrent.futures import ThreadPoolExecutor
S=bdpaths.DATA; R=S+'/na'; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H+'/../../data'); import sources as A
run=lambda *a:print(a[0],subprocess.run([sys.executable,'-W','ignore',bdpaths.code(a[0]) if not a[0].startswith('na') else H+'/'+a[0],*a[1:]],capture_output=True,text=True).stdout.strip().split('\n')[-1][:300],flush=True)
os.makedirs(R+'/fresh',exist_ok=True); os.makedirs(R+'/show',exist_ok=True)
for n in('dens','gv'):
    if not os.path.lexists(f'{R}/{n}'): os.symlink('../'+n,f'{R}/{n}')
if not os.path.exists(R+'/fresh/sample.json'): shutil.copy(R+'/sample.json',R+'/fresh/sample.json')
if not os.path.exists(R+'/show/plates.json'): run('rndsetup.py','na')
F=sorted({q['field'] for q in json.load(open(R+'/sample.json'))}); w=sys.argv[1]; t=time.time()
def put(o,f):
    if not os.path.exists(o): b=f(); open(o+'.tmp','wb').write(b); os.replace(o+'.tmp',o)
def gaia(n):
    from astropy.coordinates import SkyCoord; ra,de=map(float,n.split('_')); b=f'{R}/fresh/{n}/bar'; c=abs(SkyCoord(ra,de,unit='deg').galactic.b.deg)<10; cut=[0,14,15,15.5,16] if c else [0,14.5,15.5,16.5,17.5]
    for k in range(4): put(f'{b}/part_4_{k}.csv',lambda:A.gaia(ra,de,1.55,cut[k],cut[k+1]))
    put(b+'/g4.csv',lambda:A.join(lambda p:open(p,'rb').read(),*[f'{b}/part_4_{k}.csv' for k in range(4)]))
    q=next(l for l in open(S+'/nw/fresh/30.01_2.43/bar/gspc.tsv') if 'request=' in l); import urllib.parse,re; Q=[urllib.parse.unquote_plus(x) for x in re.search(r'\?(\S+)',q)[1].split('&')]; Q=[f'-c={ra} {de:+}' if x.startswith('-c=') else x for x in Q]
    put(b+'/gspc.tsv',lambda:A.vizier(*Q)); return n,sum(1 for _ in open(b+'/g4.csv')),sum(l[:1].isdigit() for l in open(b+'/gspc.tsv')),'crowded' if c else ''
if w=='sky': run('rndfetch.py','na','8')
elif w=='stars':
    with ThreadPoolExecutor(3) as ex:
        for r in ex.map(gaia,F): print(*r,round(time.time()-t),flush=True)
else: run('tbvars.py','na','3'); run('naebget.py'); run('naebvars.py','fetch')
print(w,'done',round(time.time()-t),'s')
