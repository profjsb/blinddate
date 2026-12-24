"""Shared style and paths for the proposed figures."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../../pilot')); import bdpaths
import os,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S=bdpaths.DATA          # results of the project so far (read only)
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); DATA=HERE+'/data'
BLUE,ORANGE,TEAL,GRAY,PURPLE='#257de0','#f47230','#00b796','#8a8a8a','#7a5cc9'; INK,TICK,AXIS='#191919','#666666','#999999'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.edgecolor':AXIS,'text.color':INK,'axes.labelcolor':INK,'xtick.color':TICK,'ytick.color':TICK,'axes.titlesize':8.5,'axes.titlelocation':'left','legend.fontsize':7,'legend.frameon':False})
def save(f,name):
    for x in('pdf','png'): f.savefig(f'{HERE}/{name}.{x}',dpi=200)
