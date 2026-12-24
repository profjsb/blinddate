"""The first N positions with an image, in the drawn order. A position with no image at the server is passed over; a missing star list stops the run. usage: dsssample.py DIR N"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,os,json
D,N=bdpaths.root(sys.argv[1]),int(sys.argv[2]); P=json.load(open(D+'/positions.json')); S=[p[0] for p in P if os.path.exists(f'{D}/det/{p[0]}.npz')]; passed=[p[0] for p in P if p[0] not in set(S) and p[0]<=(S[min(N,len(S))-1])]
print('positions with an image',len(S),'| passed over',len(passed)); S=S[:N]; miss=[k for k in S if not os.path.exists(f'{D}/gaia/{k}.tsv')]; print('star lists missing',miss)
if len(S)<N or miss: sys.exit('sample not complete')
open(D+'/sample.txt','w').write(' '.join(S))
