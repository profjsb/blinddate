"""Is S Cnc too faint out of eclipse on deep plates? Its magnitude well outside eclipse, by series and by limiting magnitude."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,numpy as np
S=bdpaths.DATA; import ebclock as eb, varclock2 as vc
r=eb.curve('S Cnc'); t,m,l,dt=(vc.arr(r,c) for c in('date_jd','magcal_magdep','limiting_mag_local','time_accuracy_days')); se=np.array([x['series'] for x in r]); no=np.array([int(x['plate_number']) for x in r]); f=1/9.48462
g=np.isfinite(m)&(np.nan_to_num(dt,nan=1)<=.02); fm=g&(m>9.8)&(m<12); i=np.where((se=='mc')&(no==35264))[0][0]; tl=t[i]
mid=np.median((((t[fm&(abs(t-tl)<4000)]-tl)*f+.5)%1-.5)/f*24); h=(((t-tl)*f+.5)%1-.5)/f*24-mid; print('mid-eclipse (faint points within 11 yr) is %+.1f h from the plate; n %d'%(mid,(fm&(abs(t-tl)<4000)).sum()))
for lo,hi in((10,13),(13,15),(15,16.5),(16.5,17.5),(17.5,19)):
    q=g&(abs(h)>14)&(l>=lo)&(l<hi); print('limit %.1f-%.1f out of eclipse n %d median %.2f, 16-84%% %s, fraction fainter than 8.8: %.2f'%(lo,hi,q.sum(),np.median(m[q]) if q.any() else np.nan,np.round(np.percentile(m[q],[16,84]),2) if q.any() else '',np.mean(m[q]>8.8) if q.any() else np.nan))
q=(se=='mc')&g; print('mc:',[(round(float(h[k]),1),round(float(m[k]),2),round(float(l[k]),1)) for k in np.where(q)[0] if l[k]>16.5 or abs(h[k])<14])
q=g&(abs(t-tl)<6000)
for a in range(-12,15,2): k=q&(h>=a)&(h<a+2); print('%+d h n %d median %.2f'%(a,k.sum(),np.median(m[k]) if k.any() else np.nan),end=' | ')
