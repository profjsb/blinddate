"""PROTOCOL-review2.md, check 1: the three demonstration plates with light curves that leave out only the plate itself. Runs figures/helpers/stageslimit.py with that one
line of ltpuls.py and lteb.py removed in memory; writes DATA/rv2/stage. usage: r2demo.py plate Vlim"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import types; bdpaths.WORK=bdpaths.DATA+'/rv2'; os.makedirs(bdpaths.WORK+'/stage',exist_ok=True); cut=" and abs(float(x['date_jd'])-tl)>.5"
for m in('ltpuls','lteb'):
    M=types.ModuleType(m); M.__file__=bdpaths.code(m+'.py'); sys.modules[m]=M; t=open(M.__file__).read(); assert t.count(cut)==1; exec(compile(t.replace(cut,''),M.__file__,'exec'),M.__dict__)
f=bdpaths.PILOT+'/figures/helpers/stageslimit.py'; sys.argv=['stageslimit.py','.',*sys.argv[1:3]]; exec(compile(open(f).read(),f,'exec'),dict(__name__='__main__',__file__=f))
