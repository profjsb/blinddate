"""PROTOCOL-review10.md, checks 1 and 2, on one plate: the strictly blind full pipeline (r8comb.py) under four settings.
  base    nothing changed (must reproduce the saved result)
  strict  an asteroid within 12 arcsec of a detection that DASCH assigns to a star is left out of the score and of the matches, matched or not
  id1     0.26% of the detections assigned to stars, drawn at random, are treated as unassigned: the share that moves more than 1 arcsec in 10 yr
  id4     the same with four times as many
usage: r10comb.py OUT R plate Vlim   writes OUT/<test>/<plate>.json   (all plates: r5run.py r10comb.py rv10)"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..']; import bdpaths
import gc,json,zlib,numpy as np, r8comb as R
PAT=list(R.PAT); STAR='if x[4]:'; SHARE=dict(base=0.,strict=0.,id1=.0026,id4=.0104)
def freed(p,k,share):
    """whether the detection at plate position k is one of the share that loses its star; the same answer every time"""
    return share>0 and zlib.crc32(f'{p} {k[0]:.1f} {k[1]:.1f}'.encode())/2**32<share
def strict(s,pd,x,y,d):
    """chance of detection, zero for an asteroid next to a detection assigned to a star; its distance is set out of reach, so it cannot count as a match either"""
    if not R.Opt.near or not len(x): return pd
    e,_=s.G8['STAR'].query(np.c_[x,y],distance_upper_bound=R.Opt.near); h=e<R.Opt.near; d[h]=99.; return np.where(h,0.,pd)
def main(OUT,D,p,V):
    R.chance=strict; R.freed=freed; r=os.path.basename(D); o=dict(plate=p,modes={m:dict(null=[]) for m in SHARE})
    for c in('','mirror','flip','rot'):
        for ms in(('base','strict'),('id1',),('id4',)):
            q=SHARE[ms[0]]; a,b=PAT[0]; assert b.count(STAR)==1; R.PAT[0]=(a,b.replace(STAR,f"if x[4] and not R8.freed(p,k,{q}):")) if q else (a,b); g=R.setup(D,p,V,c,False)
            if not c: o['modes'][ms[0]]['unassigned']=int(sum(v is not None for v in g['D'].values())); o['modes'][ms[0]]['assigned']=int(sum(v is None for v in g['D'].values()))
            for m in ms:
                z=R.run(g,False,12. if m=='strict' else 0.,c,p)
                if c: o['modes'][m]['null']+=z
                else: o['modes'][m]['real']=z; o['stars']=[n for n,_,_ in g['info']]
            g.clear(); del g; gc.collect()      # each setup holds up to 1 GB
    d=f'{OUT}/{r}/lt_blind'; os.makedirs(d,exist_ok=True); json.dump(o,open(f'{OUT}/{r}/{p}.json','w')); open(f'{d}/{p}_rot.json','w').write('{}')      # marker for r5run.py
if __name__=='__main__': main(*sys.argv[1:5])
