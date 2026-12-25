"""The chain of PROTOCOL-moon.md. The scripts of the last test (pilot/review/na*.py) are read and patched in memory to use the folder DATA/mo and this
sample's rules, so everything else is exactly their code. usage: mo.py pick|sky|stars|catalogs|ebget|ebvars"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
H=os.path.dirname(os.path.abspath(__file__)); V=os.path.join(H,'..','review'); w=sys.argv[1]; me=os.path.join(H,'mo.py')
def go(f,argv,subs):
    f=os.path.abspath(os.path.join(V,f)); s=open(f).read()
    for a,b,n in subs: assert s.count(a)==n,(f,a,s.count(a)); s=s.replace(a,b)
    sys.argv=argv; exec(compile(s,f,'exec'),dict(__name__='__main__',__file__=f))
if w=='pick': go('napick.py',['napick.py','.'],[('Random(20270116)','Random(20270125)',1),("r in('rnd','tb','nw')","r in('rnd','tb','nw','na')",1),("|{q['plate'] for q in json.load(open(S+'/nw/sample.json'))}","|{q['plate'] for r in('nw','na','ff') for q in json.load(open(f'{S}/{r}/sample.json'))}",1),('/na/','/mo/',4),("        if r['series']+r['platenum'].zfill(5) not in USED","        if 1<=n<4 and r['series']+r['platenum'].zfill(5) not in USED",1)])
elif w=='ebget': go('naebget.py',['naebget.py'],[("('na',)","('mo',)",1)])
elif w=='ebvars': go('naebvars.py',['naebvars.py','fetch'],[("('na',)","('mo',)",1)])
else: go('nafetch.py',['nafetch.py',w],[("'/na'","'/mo'",1),("'na'","'mo'",4),("run('naebget.py'); run('naebvars.py','fetch')",f"[print(k,subprocess.run([sys.executable,'-W','ignore',{me!r},k],capture_output=True,text=True).stdout.strip().split(chr(10))[-1][:300],flush=True) for k in('ebget','ebvars')]",1)])
