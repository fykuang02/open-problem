from math import exp,log
from fractions import Fraction as F
for a in map(F,[-3,-1,0,F(2,5)]):
    for x in map(F,[-3,0,4]):
        for r in map(F,[-2,0,1]):
            u=x+r
            assert a*u*u/2-x*u+(x-a*u)**2/(2*(1-a))==-x*x/2-x*r+a*r*r/(2*(1-a))
eps=.25
def tilt(a,b):
    zs=(2.,-.5)
    w=[p*exp(a*(eps*z-b)**2/(1-a)) for p,z in zip((.2,.8),zs)]
    return -log(1-a)+log(sum(w)),eps*sum(z*p for z,p in zip(zs,w))/sum(w)
for a in (-2,-.5,.3,.6):
    lo,hi=-.125,.5
    for j in range(70):
        m=(lo+hi)/2
        if tilt(a,m)[1]>m: lo=m
        else: hi=m
    d=tilt(a,m)[0]-tilt(a,0)[0]
    assert abs(tilt(a,m)[1]-m)<1e-12 and abs(m)>1e-5 and a*d<0
    print("tilt, typical entry center, change in log integral",a,round(m,8),round(d,10))
