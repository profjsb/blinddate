"""Step 1 of the chain: the filter (effective wavelength) of each sampled plate, from passband.py unchanged and Gaia synthetic UBVRI. Never reads the DASCH class except to print it.
usage: tbfilter.py R   -> R/show/band.json"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,csv,os,subprocess
from concurrent.futures import ThreadPoolExecutor
R=bdpaths.root(sys.argv[1])
if len(sys.argv)>2:
    D=f'{R}/fresh/{sys.argv[2]}'; ps=sys.argv[3:]; L=[l.rstrip('\n').split('\t') for l in open(D+'/bar/gspc.tsv') if l[:1] not in '#\n']; i=next(k for k,l in enumerate(L) if l[0].strip()=='Source'); H=[x.strip() for x in L[i]]
    with open(D+'/bar/gspc.csv','w') as o:
        o.write('source_id,ra,dec,phot_g_mean_mag,teff_gspphot,ruwe,u_jkc_mag,b_jkc_mag,v_jkc_mag,r_jkc_mag,i_jkc_mag\n')
        for l in L[i+3:]: x=dict(zip(H,(y.strip() for y in l))); o.write(','.join([x['Source'],x['RA_ICRS'],x['DE_ICRS'],x['Vmag'],'','',x['Umag'],x['Bmag'],x['Vmag'],x['Rmag'],x['Imag']])+'\n')
    sys.argv=['passband.py',D]; import passband
    print(json.dumps([passband.job(p) for p in ps])); sys.exit()
Q=json.load(open(R+'/fresh/sample.json')); os.environ.update(OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
def go(q): r=subprocess.run([sys.executable,'-W','ignore',__file__,R,q['field'],q['plate']],capture_output=True,text=True); return json.loads(r.stdout)[0] if r.stdout.strip() else dict(plate=q['plate'],n=0,err=r.stderr[-300:])
with ThreadPoolExecutor(7) as ex: O=list(ex.map(go,Q))
json.dump({o['plate']:{k:v for k,v in o.items() if k!='curve'} for o in O},open(R+'/show/band.json','w'),indent=0)
for q,o in zip(Q,O):
    try: c=next((x['class'],x['medianColortermApass']) for x in csv.DictReader(json.load(open(f"{R}/exps/{q['field']}.json"))) if x['series']+x['platenum'].zfill(5)==q['plate'] and x['solnum']=='0')
    except Exception as e: c=('?',str(e)[:40])
    print(q['plate'],q['date'][:10],'n',o['n'],'lambda %.0f +- %.0f scat %.3f'%(o.get('syn',0),o.get('syn_err',0),o.get('syn_scat',0)),'| Harvard class',c,o.get('err',''))
