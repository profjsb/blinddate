"""Build stageslimit.py from the project's stageseb.py by exact replacement: same steps, with the final variable-star code (blue light curves only, overexposed stars left out). Writes stageslimit.py next to this file."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../..')); import bdpaths
S=bdpaths.DATA; s=open(bdpaths.code('stageseb.py')).read()
for a,b in (("import varclock\n","import ltpuls\n"),("V=varclock.clock(S,p,tg);","V=ltpuls.clock(S,p,tg)"),("import ebclock\n","import lteb\n"),("EB=ebclock.clock(S,p,tg)","EB=lteb.clock(S,p,tg)"),("in ebclock.INFO.items()","in lteb.INFO.items()"),("f'{S}/show/stageseb_{p}.json'","f'{bdpaths.WORK}/stage/stage_{p}.json'")):
    assert s.count(a)==1,(a,s.count(a)); s=s.replace(a,b)
# what the figure's middle panel shows: the asteroid score around the logged time
s+="\nh=np.arange(-240,241,2)/1440.; json.dump(dict(minutes=(h*1440).tolist(),score=[float(ns['score'](tru+q)) for q in h],npul=len(V),neb=len(EB),pul=sorted(V),eb=sorted(EB)),open(f'{bdpaths.WORK}/stage/score_{p}.json','w'))\n"
open(bdpaths.code('stageslimit.py'),'w').write(s.replace("abspath(__file__)),'..'","abspath(__file__)),'../..'"))
