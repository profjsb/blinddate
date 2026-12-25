"""Asteroids predicted on one plate at its logged time (the corrected count's test). usage: tbcount.py plate Vcount"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys; S=bdpaths.DATA; PL_=sys.argv[1]; VC_=sys.argv[2]; sys.argv=['x',S+'/tb',PL_,VC_]; 
exec(open(bdpaths.code('rndmatch.py')).read().split("cand=[]; mean=[]")[0]); tru=Time(P[2].rstrip('Z')).jd+(6.53/24 if PL_=='mf10523' else 0); W=[Site(*q) for q in SITES]
k=int(np.argmax([w.score(tru) for w in W])); M=W[k].score(tru,True)[1]; print('N',PL_,VC_,sum(m[1]<=float(VC_) for m in M),sum(m[1]<=float(VC_) and m[2]<12 for m in M))
