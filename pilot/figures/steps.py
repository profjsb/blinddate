"""The order of the steps, one column wide."""
from common import *; from matplotlib.patches import FancyBboxPatch,Polygon
f=plt.figure(figsize=(3.4,5.68)); a=f.add_axes([0,0,1,1]); a.set_xlim(0,100); a.set_ylim(1.8,169); a.axis('off'); LINE='#666666'
def box(x,y,w,h,b,t,ec=AXIS):
    """x center, y top"""
    a.add_patch(FancyBboxPatch((x-w/2,y-h),w,h,boxstyle='round,pad=0,rounding_size=1.8',fc='white',ec=ec,lw=1.1)); a.text(x,y-3.9,b,ha='center',va='center',fontsize=7.3,fontweight='bold'); a.text(x,y-7.1,t,ha='center',va='top',fontsize=6.3,linespacing=1.24)
def ar(x,y0,y1): a.annotate('',(x,y1),(x,y0),arrowprops=dict(arrowstyle='-|>',color=LINE,lw=1,shrinkA=0,shrinkB=0,mutation_scale=7))
def ln(x,y): a.plot(x,y,color=LINE,lw=1,solid_capstyle='butt')
box(50,168,84,15.6,'1  Where, how wide, how deep','Blind astrometric solution, matched to Gaia: position,\nplate scale, field area, limiting magnitude'); ar(50,152.4,148.4)
box(50,148.4,84,15.6,'2  Filter','Effective wavelength from the brightness order of the\nstars. Sets how bright each variable should look',PURPLE); ar(50,132.8,128.9)
a.add_patch(Polygon([(33,120.4),(50,128.9),(67,120.4),(50,111.9)],fc='#f4f4f4',ec=LINE,lw=1.1)); a.text(50,120.4,'Plate scale?',ha='center',va='center',fontsize=7,fontweight='bold')
ln([33,17],[120.4,120.4]); ar(17,120.4,107); ln([67,83],[120.4,120.4]); ar(83,120.4,107); ar(50,111.9,107)
for x,y,t,h in((17,123,'up to 205″/mm','center'),(83,123,'over 450″/mm','center'),(52,109.8,'205–450','left')): a.text(x,y,t,ha=h,va='center',fontsize=6.3,color='#444444')
box(17,107,33,22.6,'3a  Star motions','Refit WCS and date.\nUp to 110″/mm:\nabout 0.2 yr.\nCoarser: 1–2 yr',BLUE); box(50.4,107,30,22.6,'3b  Star motions','Same fit.\nMedian error\n1–2 yr',BLUE); box(83,107,33,22.6,'3c  No date yet','Too coarse to use.\nWindow = working\nlife of the\ntelescope')
for x in(17,50.4,83): ln([x,x],[84.4,81.4])
ln([17,83],[81.4,81.4]); ar(50,81.4,77.4)
box(50,77.4,84,11.6,'4  Night','Sun down, field up at the telescope: about 18% of hours',GRAY); ln([50,50],[65.8,62.8]); ln([25,75],[62.8,62.8]); ar(25,62.8,58.8); ar(75,62.8,58.8)
box(25.2,58.8,48,24.2,'5a  Asteroids','Known orbits against\ndetections that match\nno star. Gives the\ntime to minutes',TEAL); box(74.8,58.8,48,24.2,'5b  Variables','Pulsating stars and eclipsing\nbinaries. Phases from other\ndated plates. Overexposed\nstars left out',ORANGE)
for x in(25,75): ln([x,x],[34.6,31.6])
ln([25,75],[31.6,31.6]); ar(50,31.6,27.6)
box(50,27.6,98,25.2,'6  Combine the likelihoods','ln L = ln L(asteroids) + ln L(variables)\nReport the best date only if\n(1) at least one asteroid matches,\n(2) it leads every other date by 4 in ln L, and\n(3) it does as well as 15 broken searches of the same plate')
save(f,'steps')
