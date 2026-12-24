"""Collects data/survey.json from results/dss. Run from pilot/figures."""
import json,datetime as dt
R=json.load(open('../results/dss/main.json')); O=json.load(open('../results/dss/main_off.json')); yr=lambda s:(lambda d:d.year+(d.timetuple().tm_yday-.5)/(366 if d.year%4==0 else 365))(dt.date.fromisoformat(s[:10])); im=[]
for r in R:
    x=yr(r['DATE-OBS']); e=r['t']-x; s=max(r['formal'],r['jack']); im.append([round(x,3),round(e,3),round(s,3),int(r['SURVEY']=='POSSI-E'),r['REGION'] if abs(e)>1 and abs(e)>4*s else ''])
json.dump(dict(images=im,trails=[[x[0],int(o['survey']=='POSSI-E')] for o in O for x in o['hits']]),open('data/survey.json','w')); print(len(im),sum(i[4]!='' for i in im))
