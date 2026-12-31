"""Check the disk Green projection underlying the two variance sandwiches."""
from cmath import exp
from math import log, pi
def G(r,z,w):
    return log(abs((r*r-z*w.conjugate())/(r*(z-w))))/(2*pi)
def sweep(r,z,N=512):
    for j in range(N):
        w=r*exp(2j*pi*j/N)
        yield w,(r*r-abs(z)**2)/abs(w-z)**2/N
err=0.
for z in (.1+.2j,-.2-.05j,.11-.25j):
    for r in (.55,.7,.85):
        a=list(sweep(r,z))
        for k in range(6):
            err=max(err,abs(sum(p*w**k for w,p in a)-z**k))
        for u in (.17-.03j,.91+.02j):
            clipped=G(r,z,u) if abs(u)<r else 0.
            err=max(err,abs(G(1,z,u)-sum(p*G(1,w,u) for w,p in a)-clipped))
assert err<1e-12
print('Disk harmonic sweep and stopped Green potentials checked to 1e-12')
