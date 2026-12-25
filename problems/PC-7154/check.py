"""Floating arithmetic checks of geometric identities, not kinetic time stepping."""
from math import sin,cos,pi,acos,sqrt,atan,log
from itertools import product
def quartet(x,a):
    y = acos((sin(x)-sin(a*x))/(2*sin((1+a)*x/2)))-(1+a)*x/2
    return x,y,y+(1+a)*x,pi-a*x
count=0
for r in range(2,9):
    x = 10.**(-r)
    for i in range(101):
        a = 2+i/100
        x,y,z,h = quartet(x,a)
        assert abs(x+y+pi-z-h)<2e-15
        assert abs(sin(x)+sin(y)-sin(z)-sin(h))<2e-15
        assert abs(y-2*atan(sqrt(a)))<3*x
        F = (cos(x)+cos(z))**2 + 4*sin(x)*sin(z)
        assert abs(F-(cos(y)-cos(h))**2)<3e-15
        d=1e-5
        lo,hi=quartet(x,a-d),quartet(x,a+d)
        for j in (1,2):
            assert .1 < (hi[j]-lo[j])/(2*d)<.4
        count+=1
print("Regular dilations and crossed Jacobians:",count)
# Log-ratio bound with g_y,g_z <= 4. If g_x>2(g_h+4)
# then D >= g_x/(64*g_h) before the collision weight.
count=0
for u,v in product([10.**j for j in range(-6,7)],repeat=2):
    for b,c in product([.01,.5,2.,4.],repeat=2):
        D=(u+b-c-v)**2/(u*v*b*c)
        assert max(log(u),0)<=log(64)+max(log(v),0)+log(1+D)+1e-12
        count+=1
print("Reciprocal-occupation log bounds:",count)
