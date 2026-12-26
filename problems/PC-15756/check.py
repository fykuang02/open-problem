import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from numpy.polynomial.legendre import leggauss

# Three dimensions, unnormalized volume in a restricted inward-moving
# slab set, normal velocity density 1/2.
eta = .24
q, wt = leggauss(48)
z = (.21+.03*q)[:, None]
b = (.18+.03*q)[None, :]
chi = lambda x: np.exp(-1/(x*(1-x)))
values = []
for t in (10., 100., 1000., 10000.):
    S = (chi(z+b)-chi(z))*(b/t)**(eta-1)
    v = .03**2/(2*t)*np.sum(S*S*wt[:,None]*wt[None,:])
    values.append(v/t**(1-2*eta))
assert min(values)>0 and max(values)/min(values)<1+1e-12
print("slab restricted variance / t^(1-2 eta) %.11g" % values[0])

def path(y, angle, count=16):
    r = .3
    p = np.array([np.sqrt(r*r-y*y),y])
    u = np.array([np.cos(angle),np.sin(angle)])
    pts = [p]
    for j in range(count):
        c = np.array([float((j+1)%2),0.])
        a = c-p
        dist = u@a
        discr = dist**2-(a@a-r*r)
        assert discr>0
        length = dist-np.sqrt(discr)
        assert length>0
        p = p+length*u
        n = (p-c)/r
        u = u-2*(u@n)*n
        u /= np.linalg.norm(u)
        pts.append(p)
    return np.array(pts)

def prefix(p):
    return np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))

tested = 0
ratio = 0.
for a in range(1,31):
    p = path(a*1.e-13,2.e-13*a)
    other = path(-a*1.e-13,-1.e-13*a)
    d = np.linalg.norm(p-other,axis=1)
    lhs = abs(prefix(p)-prefix(other))
    rhs = d[0]+d[1:]
    assert np.all(lhs<=rhs+2e-13)
    ratio = max(ratio,max(lhs/(rhs+2e-13)))
    tested += len(lhs)
print("reflected prefix comparisons",tested,"maximum ratio %.4f" % ratio)
