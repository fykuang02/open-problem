from math import exp,pi,sin,cos,sinh
from fractions import Fraction as F
# Paired partial fractions on a real grid.  Tail <= 2*(w/2pi)^2/t^4/N.
N=8192
for w in [.2,3,13,33]:
    for t in [1,2,9]:
        direct=(w/(2*t*sinh(w/(2*t))))**2/t**2
        test=t**-2
        for k in range(1,N+1):
            a=w/(2*pi*k)
            test+=2*((1/t-1/(t-1j*a))**2).real
        assert abs(direct-test)<=2*(w/(2*pi))**2/t**4/N+1e-11
print('12 signed transform checks within tail bounds')
# Exact coefficient sum and arcsine mass at u0=1/2
for h in [8,24,64]:
    a=[0]*(h+1)
    b=[1]+[0]*h
    K=[0]*(h+1)
    for j in range(h+1):
        u=(0 if j%2 else (-1)**(j//2))
        K=[y+u*x for y,x in zip(K,b)]
        a,b=b,[(2 if j else 1)*(2*(b[i-1] if i else 0)-b[i])-a[i] for i in range(h+1)]
    d=h//2+1
    assert sum(F(x,2**i) for i,x in enumerate(K))==d
    assert sum(map(abs,K))**2<=d*d*100**h
    print("h",h,"normalized arcsine integral",F(d+1,2*d**2))
