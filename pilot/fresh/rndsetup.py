"""Data folders for the random sample, in the layout the unmodified model code expects."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,os,sys,math
R=bdpaths.root(sys.argv[1]); Q=json.load(open(R+'/fresh/sample.json')); P={}
for q in Q:
    n=q['field']; d=f'{R}/fresh/{n}'; os.makedirs(d+'/bar/tiles',exist_ok=True); os.makedirs(d+'/web',exist_ok=True)
    if not os.path.exists(d+'/web/exps_m44.json'): os.symlink(f'{R}/exps/{n}.json',d+'/web/exps_m44.json')
    ra,de=map(float,n.split('_')); c=math.cos(math.radians(de)); json.dump([(ra+(i-2.5)*.34/c,de+(j-2.5)*.34) for i in range(6) for j in range(6)],open(d+'/bar/tiles.json','w'))
    P[q['plate']]=(q['ra'],q['dec'],q['date']+'Z',q['exptime'],str(q['lim'])); os.makedirs(f"{R}/show/{q['plate']}",exist_ok=True)
json.dump(P,open(R+'/show/plates.json','w')); print(len(P))
