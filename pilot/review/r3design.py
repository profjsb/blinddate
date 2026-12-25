"""PROTOCOL-review3.md, check 5: the plates behind every cutout used in tuning the sky-survey fit, dated or not, from the saved fits and the image headers on disk. Writes pilot/results/dss/design_plates.json. usage: r3design.py"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,glob; from astropy.io import fits
D=bdpaths.DATA+'/dss/'; P={}; ids=set()
for d in('design','design2'):
    ids|={os.path.basename(f).split('.')[0] for f in glob.glob(D+d+'/det/*')+glob.glob(D+d+'/img/*')}
    for f in glob.glob(D+d+'/img/*'):
        try: h=fits.getheader(f); P[os.path.basename(f).split('.')[0]]=tuple(str(h.get(k) or '').strip() for k in('SURVEY','REGION','PLATEID'))
        except Exception: pass
for f in('d3','d5','d7','e7'): P.update({str(r['id']):(r['SURVEY'],r['REGION'],r['PLATEID']) for r in json.load(open(D+f+'.json'))})
P={k:v for k,v in P.items() if v[1]}; T={(r['SURVEY'],r['REGION'],r['PLATEID']) for r in json.load(open(bdpaths.RESULTS+'/dss/main.json'))}; A=set(P.values())
print('tuning cutouts',len(ids|set(P)),', plate known for',len(P),', unknown',len(ids-set(P)),sorted(ids-set(P))[:12],'; plates',len(A),', also in the test',len(A&T)); json.dump(sorted(map(list,A)),open(bdpaths.RESULTS+'/dss/design_plates.json','w'),indent=0)
