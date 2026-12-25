"""PROTOCOL-review3.md, check 1, on the three demonstration plates: r2demo.py with exposures averaged; writes DATA/rv3/stage. usage: r3demo.py plate Vlim"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..']; import bdpaths,r3exp
s=open(H+'/r2demo.py').read()
for a,b in(("'/rv2'","'/rv3'"),("t.replace(cut,'')","r3exp.patch(m,t.replace(cut,''))")): assert s.count(a)==1; s=s.replace(a,b)
exec(compile(s,H+'/r2demo.py','exec'),dict(__name__='x',__file__=H+'/r2demo.py',r3exp=r3exp))
