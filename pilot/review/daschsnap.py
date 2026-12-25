"""Keep DASCH's own times for the 1926 MF plates as they were served on the day of the run, because the archive may correct them later.
For mf10050-mf11060 (the affected run is mf10104-mf11002): the plate record and the metadata of the full-plate mosaic, with its FITS header (DATE-OBS), word for word.
Only the signed part of download links is cut off. Writes pilot/results/mf/dasch_YYYY-MM-DD/. Resumable within a day. usage: daschsnap.py [workers]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import base64,csv,datetime,gzip,hashlib,json,re,subprocess,time
from concurrent.futures import ThreadPoolExecutor
API='https://api.starglass.cfa.harvard.edu/public/'; now=lambda:datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'); DAY=now()[:10]; T=bdpaths.DATA+'/mfl/snap_'+DAY; O=bdpaths.RESULTS+'/mf/dasch_'+DAY; os.makedirs(T,exist_ok=True)
def cut(x):
    if isinstance(x,dict): return {k:cut(v) for k,v in x.items()}
    if isinstance(x,list): return [cut(v) for v in x]
    return x.split('?')[0] if isinstance(x,str) and x.startswith('http') else x
def ask(a):
    for k in range(6):
        b,_,s=subprocess.run(['curl','-s','-m','40','-w','\n%{http_code}']+a,capture_output=True,text=True).stdout.rpartition('\n')
        try:
            if s=='200': return 200,cut(json.loads(b))
            if s in('400','404','422'): return int(s),b[:200]      # 422: never scanned
        except ValueError: pass
        time.sleep(1+2*k)
    return 0,None
def go(n):
    p=f'mf{n:05d}'; f=f'{T}/{p}.json'
    if os.path.exists(f): return json.load(open(f))
    s,r=ask([API+'plates/p/'+p]); m,q=ask(['-X','POST',API+'dasch/dr7/mosaic_package','-H','content-type: application/json','-d',json.dumps(dict(plate_id=p,binning=16))]); o=dict(plate=p,retrieved=now(),record_status=s,record=r,mosaic_status=m,mosaic=q)
    if s and m: json.dump(o,open(f,'w'))
    return o
def main():
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 4) as ex: R=list(ex.map(go,range(10050,11061)))
    bad=[o['plate'] for o in R if not o['record_status'] or not o['mosaic_status']]
    if bad: sys.exit(f'{len(bad)} plates missing, run again: {bad[:10]}')
    os.makedirs(O,exist_ok=True); rows=[]
    with gzip.GzipFile(O+'/plates.jsonl.gz','wb',mtime=0) as g:
        for o in R:
            A=((o['mosaic'] or {}).get('metadata') or {}).get('astrometry') or {} if o['mosaic_status']==200 else {}; h=gzip.decompress(base64.b64decode(A['b01HeaderGz'])).decode('latin1') if A.get('b01HeaderGz') else ''; H=[h[i:i+80].rstrip() for i in range(0,len(h),80)] if h and '\n' not in h[:400] else [l.rstrip() for l in h.split('\n')]
            if A: A['b01HeaderGz']='decoded in fits_header'
            o['fits_header']=[l for l in H if l]; g.write((json.dumps(o,ensure_ascii=False)+'\n').encode()); r=o['record'] if o['record_status']==200 else {}; d=re.search(r"DATE-OBS=\s*'([^']*)'",'\n'.join(H)); L=r.get('location') or {}; E={e['number']:e for e in A.get('exposures') or [] if e}
            for c in r.get('catalog_exposures') or [{}]: e=E.get(c.get('exposure_num'),{}); rows.append([o['plate'],c.get('exposure_num',''),c.get('datetime',''),d[1].strip() if d else '',e.get('midpointDate',''),e.get('dateSource',''),c.get('exposure_length',''),L.get('name',''),L.get('lat',''),L.get('lon',''),o['retrieved']])
    with open(O+'/times.csv','w',newline='') as f: w=csv.writer(f,lineterminator='\n'); w.writerow('plate,exposure,record_datetime,fits_DATE-OBS,mosaic_midpointDate,date_source,exposure_min,listed_site,site_lat,site_lon,retrieved_utc'.split(',')); w.writerows(rows)
    print(len(R),'plates,',sum(o['record_status']==200 for o in R),'records,',sum(len(o['fits_header'])>5 for o in R),'FITS headers,',len(rows),'exposures',R[0]['retrieved'],R[-1]['retrieved'])
    for n in('plates.jsonl.gz','times.csv'): print(hashlib.sha256(open(f'{O}/{n}','rb').read()).hexdigest(),n,os.path.getsize(f'{O}/{n}'))
main()
