from fractions import Fraction as F
import math

def lower_exp(x):
    t=1
    v=t
    for i in range(1,25):
        t=t*x/i
        v+=t
    return v
for q,sign in zip(map(F,("1/8","1","9/2","9")),(1,-1,1,-1)):
    c=16*q*(q-4)
    lo=max(0,1-(q-4)**2)
    hi=1/lower_exp((q-4)**2)
    lim=1-2*q+c*(lo if sign*c>=0 else hi)
    assert sign*lim>0
    print("q",q,"certified sign",sign)
# A Gaussian test, k=exp(-r^2), uses z=-log(cos(theta)).
# Integrate through z=25. The contribution beyond this cutoff is omitted.
for L in (50,200,1000,5000):
    count=400
    length=math.acos(math.exp(-25))
    val=0
    for i in range(count):
        y=L+math.log(math.cos(length*(i+.5)/count))
        low,high=y,2*y
        for _ in range(65):
            q=(low+high)/2
            if q-.5*math.log(q)<y:
                low=q
            else:
                high=q
        val+=2*L/(2*q-1)
    print("L",L,"right end scaled partial integral",round(length*val/count,7))
    assert abs(length*val/count-math.pi/2)<0.08
