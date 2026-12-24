import math
A=[('i30090','Carlova',-2.1,-.1,-20.19,14.59),('i30090','Cyrene',-6.7,-1.3,-23.88,.634),('rh05820','Melpomene',-2,.5,1.381,10.95),('rh05820','Fortuna',-3.8,2.4,1.861,1.699),('rh05820','Penelope',5.8,.7,-8.705,6.767),('rh05820','Eos',-.7,.2,-4.612,7.79),('rh05820','Budrosa',1.,-.2,-3.952,-.05486)]
for p,sg in(('i30090',.8*1.0),('rh05820',None)):
    s=[a for a in A if a[0]==p]; N=sum(a[2]*a[4]+a[3]*a[5] for a in s); D=sum(a[4]**2+a[5]**2 for a in s); t=N/D
    r=[math.hypot(a[2]-t*a[4],a[3]-t*a[5]) for a in s]; dof=2*len(s)-1; sig=math.sqrt(sum(x*x for x in r)/dof); print(p,'clock offset %.1f min +- %.1f min; residual per axis %.2f"'%(t*60,60*sig/math.sqrt(D),sig),[(a[1],round(60*(a[2]*a[4]+a[3]*a[5])/(a[4]**2+a[5]**2))) for a in s])
