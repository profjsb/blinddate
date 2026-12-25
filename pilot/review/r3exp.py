"""Exposure averaging for the variable-star clock (PROTOCOL-review3.md, check 1). patch(name, source) returns the source of ltpuls.py or lteb.py with
 - every template magnitude corrected for the average of the template's flux over its own exposure, the fit being repeated three times, and
 - the prediction for the plate averaged over the plate's own exposure.
Nothing else changes. lengths() makes the table of exposure lengths from DASCH's lists: DATA/rv3/explen.json."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,glob,collections,numpy as np
NF=4000; XF=np.arange(NF+1)/NF; X4=np.arange(400)/400; TAB=bdpaths.DATA+'/rv3/explen.json'; _T={}; LOG={}      # LOG: star -> largest change of a predicted magnitude over the cycle
def lengths():
    """(series, plate, exposure) -> minutes, and the median of each series"""
    D=bdpaths.DATA; E={}
    for f in glob.glob(D+'/*/exps/*.json')+glob.glob(D+'/ff/*_*.json')+glob.glob(D+'/web/e*.json'):
        try: R=list(csv.DictReader(json.load(open(f))))
        except Exception: continue
        for r in R:
            if r.get('exptime') and r.get('series') and r.get('platenum') and float(r['exptime'])>0: E[f"{r['series']}{int(r['platenum'])}/{int(r['expnum'] or 0)}"]=float(r['exptime'])
    S=collections.defaultdict(list)
    for k,v in E.items(): S[k.rstrip('0123456789').rstrip('/').rstrip('0123456789')].append(v)
    os.makedirs(D+'/rv3',exist_ok=True); json.dump(dict(plate=E,series={k:float(np.median(v)) for k,v in S.items()},all=float(np.median(list(E.values())))),open(TAB,'w')); return len(E),len(S)
def days(r):
    """exposure length in days of each light-curve row"""
    if not _T: _T.update(json.load(open(TAB)))
    P,S,a=_T['plate'],_T['series'],_T['all']; o=[]
    for x in r:
        k=f"{x['series']}{int(x['plate_number'])}/"; v=P.get(k+(x.get('exposure_number') or '0'),P.get(k+'0')); o.append(v if v else S.get(x['series'],a))
    return np.array(o)/1440
def average(G,ph,w):
    """magnitude of the flux averaged over the phases ph-w/2..ph+w/2 of the template G (400 phases), and its value at ph"""
    g=np.interp(XF,np.r_[X4,1.],np.r_[G,G[0]]); F=10**(-.4*g); C=np.r_[0,np.cumsum((F[1:]+F[:-1])/2)]/NF; tot=C[-1]; ph=np.asarray(ph,float)%1; w=np.broadcast_to(np.maximum(w,1e-9),ph.shape)
    cum=lambda x:np.floor(x)*tot+np.interp(x-np.floor(x),XF,C); now=np.interp(ph,XF,g); a=-2.5*np.log10(np.maximum(cum(ph+w/2)-cum(ph-w/2),1e-300)/w); return np.where(w>2/NF,a,now),now
def harm(A,m,c,ph,K,w,rob,design,v):
    """harmonic template, refitted three times with the exposure correction; returns coefficients and residuals"""
    clip=lambda c:np.clip(design(X4,K)@c,v['max']-1,v['max']+v['amp']+1)
    for _ in range(3): a,b=average(clip(c),ph,w); d=a-b; c,_l=rob(A,m-d)
    a,b=average(clip(c),ph,w); return c,m-(a-b)-A@c
def eb(template,v,t,m,tc,T):
    """eclipsing template with the same correction. For EA stars each of the six eclipse widths is corrected and refitted on its own and the best is kept: corrected
    with a width that is too large, the fit would stay there."""
    import lteb
    def fit():
        z=template(v,t,m,tc); d=0
        for _ in range(3):
            if z is None: return None
            a,b=average(z[1],(t-tc)*z[0],T*z[0]); d=a-b; z=template(v,t,m-d,tc)
        return z
    if v['type']!='EA': return fit()
    DM=lteb.DM; best=None
    try:
        for w in DM:
            lteb.DM={w:DM[w]}; z=fit()
            if z is None: continue
            e=np.log1p(((m-average(z[1],(t-tc)*z[0],T*z[0])[0])/.2)**2/2).sum()
            if best is None or e<best[0]: best=(e,z)
    finally: lteb.DM=DM
    return best and best[1]
def own(G,f,R,plate,name):
    """the template as this plate's exposure would record it"""
    T=float(json.load(open(R+'/show/plates.json'))[plate][3])/1440; a,b=average(G,X4,T*f); LOG[name]=float(abs(a-b).max()); return a
def patch(m,s):
    def sub(a,b):
        nonlocal s; assert s.count(a)==1,(m,a,s.count(a)); s=s.replace(a,b)
    if m=='ltpuls':
        sub('A=design((tt-tc)*f,K); c,_=rob(A,mm); res=mm-A@c;',"A=design((tt-tc)*f,K); c,_=rob(A,mm); c,res=EX.harm(A,mm,c,(tt-tc)*f,K,EX.days(r)[g]*f,rob,design,v);")
        sub('ph=((tg-tc)*f)%1; L=G',"G=EX.own(G,f,S,plate,v['name']); ph=((tg-tc)*f)%1; L=G")
    else:
        sub('z=template(v,t[g],m[g],tc)','z=EX.eb(template,v,t[g],m[g],tc,EX.days(r)[g])'); sub('L=G[(((tg-tc)*f)%1*400)',"G=EX.own(G,f,R,plate,v['name']); L=G[(((tg-tc)*f)%1*400)")
    return 'import r3exp as EX\n'+s
if __name__=='__main__': print(lengths())
