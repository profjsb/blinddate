"""PROTOCOL-review5.md, check 3: reference stars over the searched area of each plate of Tests 1-5, in 16 patches of 700 arcsec radius on a 4 x 4 grid. They come from APASS as Starglass
serves it, a sky catalog (positions for epoch 2000, with proper motions) that knows nothing of the plate. Writes DATA/rv5/stars/<plate>_<patch>.csv. usage: r5stars.py. Resumable."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import csv,json,math,subprocess,time; from concurrent.futures import ThreadPoolExecutor
D=bdpaths.DATA; O=D+'/rv5/stars'; os.makedirs(O,exist_ok=True); G=(-.44,-.147,.147,.44)
def job(a):
    p,i,ra,de=a; o=f'{O}/{p}_{i}.csv'
    if os.path.exists(o): return 0
    for k in range(5):
        r=subprocess.run(['curl','-s','-m','45','-X','POST','https://api.starglass.cfa.harvard.edu/public/dasch/dr7/querycat','-H','content-type: application/json','-d',json.dumps(dict(refcat='apass',ra_deg=round(ra%360,5),dec_deg=round(de,5),radius_arcsec=700))],capture_output=True,text=True).stdout
        try:
            R=json.loads(r); assert isinstance(R,list) and R[0].startswith('ref_text'); q=[x for x in csv.DictReader(R) if x['pm_ra_masyr'] and x['pm_dec_masyr'] and x['stdmag']]
            with open(o+'.part','w') as f: f.write('ra,dec,epoch,pmra,pmdec,mag\n'); f.writelines(','.join(x[c] for c in('ra_deg','dec_deg','pos_epoch','pm_ra_masyr','pm_dec_masyr','stdmag'))+'\n' for x in q)
            os.rename(o+'.part',o); return len(q)
        except Exception: time.sleep(1+2*k)
    return -1
if __name__=='__main__':
    J=[]; t=time.time()
    for i,(gx,gy) in enumerate((x,y) for x in G for y in G):      # first patch of every plate, then the second, so a partial run is spread evenly
        for r in('rnd','tb','nw','na','mo'):
            for q in json.load(open(f'{D}/{r}/fresh/sample.json')): de=q['dec']+gy*q['h']; J.append((q['plate'],i,q['ra']+gx*q['w']/max(math.cos(math.radians(de)),.05),de))
    with ThreadPoolExecutor(6) as ex: Z=list(ex.map(job,J))
    print(len(J),'patches; fetched',sum(z>0 for z in Z),'; on disk already or empty',Z.count(0),'; failed',Z.count(-1),round(time.time()-t),'s')
