"""Build stageslimit.py from the project's stageseb.py by exact replacement: same steps, with the final variable-star code (blue light curves only, overexposed stars left out). Writes only to this session's folder."""
S='/private/tmp/claude-501/s/657388081850/scratchpad'; W='/private/tmp/claude-501/s/614807069942/scratchpad'; s=open(S+'/code/stageseb.py').read()
for a,b in (("import varclock\n","import ltpuls\n"),("V=varclock.clock(S,p,tg);","V=ltpuls.clock(S,p,tg)"),("import ebclock\n","import lteb\n"),("EB=ebclock.clock(S,p,tg)","EB=lteb.clock(S,p,tg)"),("in ebclock.INFO.items()","in lteb.INFO.items()"),("f'{S}/show/stageseb_{p}.json'","f'"+W+"/stage/stage_{p}.json'")):
    assert s.count(a)==1,(a,s.count(a)); s=s.replace(a,b)
# what the figure's middle panel shows: the asteroid score around the logged time
s+="\nh=np.arange(-240,241,2)/1440.; json.dump(dict(minutes=(h*1440).tolist(),score=[float(ns['score'](tru+q)) for q in h],npul=len(V),neb=len(EB),pul=sorted(V),eb=sorted(EB)),open(f'"+W+"/stage/score_{p}.json','w'))\n"
open(W+'/stageslimit.py','w').write(s)
