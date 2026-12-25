import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,numpy as np
R=bdpaths.root(sys.argv[1]); Q=json.load(open(R+'/fresh/sample.json')); D=[]
for q in Q:
    d=json.load(open(f"{R}/show/pt_{q['plate']}.json")); d['null']=[x for c in('mirror','flip','rot') for x in json.load(open(f"{R}/show/pt_{q['plate']}_{c}.json"))['null']]; d['ctl']=[json.load(open(f"{R}/show/pt_{q['plate']}_{c}.json")) for c in('mirror','flip','rot')]; D.append(d)
print('both clocks: M=margin, C=lead over the best broken search'); 
for nm in(1,2):
  for M in(3,4,5,6):
    for C in(-9,0,1,2,3):
        r=w=f=n=fv=0; wl=[]
        for d in D:
            b=d['both']; nl=[x[0] for x in d['null']]
            if b['margin']>=M and b['peak']-max(nl)>=C and b['nmatch']>=nm:
                k=abs(b.get('minus_log',99))<=.5; r+=k; w+=not k; wl+=[] if k else [d['plate']]
            for i,x in enumerate(d['null']): n+=1; f+=x[1]>=M and x[2]>=nm and x[0]-max(nl[:i]+nl[i+1:])>=C
            for x in d['null_var']: fv+=x[1]>=M and x[2]>=nm and x[0]-max(nl)>=C
        print('match>=%d M%d C%+d right %2d wrong %d %s | broken searches passing %d of %d = %.1f%%'%(nm,M,C,r,w,wl,f,n,100*f/n),'| real asteroids+broken var passing',fv)
