"""Ramp telescoping, circle kernel integral and dyadic endpoint."""
from fractions import Fraction as F
from math import sin, pi, log

for L in range(1,101):
    u = [F((j*j+3*j)%13, 3) for j in range(L+1)]
    f = [int(x)+F(2,7) for x in u]
    a = sum(F(x,L)*(f[x]-f[x-1]) for x in range(1,L+1))
    assert a == f[-1]-sum(f[:-1])/L
print("ramp identity passed for L=1,...,100")
for j in (1,2,8,32,128,512):
    M=65536
    integral=sum(2*sin(pi*j*(t+.5)/M)**2/sin(pi*(t+.5)/M)
                 for t in range(M))/M
    exact=4/pi*sum(1/(2*k+1) for k in range(j))
    assert abs(exact-integral) < 0.0001
    print("j",j,"integral %.7f, ratio to log(2+j) %.7f"%(integral,integral/log(j+2)))
for l in range(1,21):
    t=2**l
    H=t**-2*l**-3
    a=(H/t)**(1/3)
    assert abs((t*a+H/a**2)*l-2)<1e-12
print("endpoint shell majorant is harmonic")
