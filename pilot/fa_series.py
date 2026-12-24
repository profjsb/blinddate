import json,re,sys,numpy as np,collections,warnings; warnings.simplefilter('ignore')
src=open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'daynight_veto.py')).read().split('sr,sd=sun(jd)')[0]; exec(src)
ser=np.array([x['series'] for x in R]); hr=(jd+.5)%1*24; f=ser=='fa'
def good(jd,site,tw=-6):
    la,lo=sites[site]; a,b=sun(jd); return (alt(jd,a,b,la,lo)<tw)&(alt(jd,ra,de,la,lo)>0)
print('fa plates per site OK fraction',{s:round(float(good(jd,s)[f].mean()),3) for s in sites})
best=max(sites,key=lambda s:good(jd,s)[f].mean()); anyok=np.zeros(len(R),bool)
for s in sites: anyok|=good(jd,s)
bad=f&~anyok; print('best site',best,'flagged',bad.sum()); yr=2000+(jd-2451545)/365.25
print('flagged by year',collections.Counter(yr[bad].astype(int)).most_common(12)); print('all fa by year',sorted(collections.Counter(yr[f].astype(int)).items()))
print('UT hour hist flagged',np.histogram(hr[bad],24,(0,24))[0]); print('UT hour hist all fa',np.histogram(hr[f],24,(0,24))[0])
for h in (-24,-18,-12,-10,-7,-6,-5,-4,-3,-2,-1,1,2,3,4,5,6,7,10,12,18,24): print(f'{h:+d}h:{good(jd+h/24,best)[bad].mean():.2f}',end=' ')
print()
# hour-angle sanity: do flagged plates agree with one alternative clock?
la,lo=sites[best]; st=(280.46061837+360.98564736629*(jd-2451545)+lo)%360; ha=((st-np.degrees(ra)+180)%360-180)/15
print('HA at best site: normal fa',np.percentile(ha[f&~bad],[5,25,50,75,95]).round(1),' flagged',np.percentile(ha[bad],[5,25,50,75,95]).round(1),' flagged -12h',np.percentile(((ha[bad]-12.03+12)%24)-12,[5,25,50,75,95]).round(1))
