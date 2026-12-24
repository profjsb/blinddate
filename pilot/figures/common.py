"""Shared style for the paper's figures. Each script reads only data/ and writes NAME.pdf and NAME.png.
usage: python SCRIPT.py [OUT]     OUT defaults to ../../paper/figures"""
import json,os,sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE=os.path.dirname(os.path.abspath(__file__)); DATA=HERE+'/data'; OUT=sys.argv[1] if len(sys.argv)>1 else os.path.normpath(HERE+'/../../paper/figures')
BLUE,ORANGE,TEAL,GRAY,PURPLE='#257de0','#f47230','#00b796','#8a8a8a','#7a5cc9'; INK,TICK,AXIS,NONE='#191919','#666666','#999999','#dcdcdc'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.edgecolor':AXIS,'text.color':INK,'axes.labelcolor':INK,'xtick.color':TICK,'ytick.color':TICK,'axes.titlesize':8.5,'axes.titlelocation':'left','legend.fontsize':7,'legend.frameon':False})
def load(n): return json.load(open(f'{DATA}/{n}.json'))
def save(f,name):
    for x in('pdf','png'): f.savefig(f'{OUT}/{name}.{x}',dpi=200)
