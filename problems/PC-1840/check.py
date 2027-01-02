"""Canonical two-body spectral doublet. Only NumPy is required."""
import numpy as np
u, w = np.polynomial.legendre.leggauss(56)
b = 1 + u[:,None]**2 + u[None,:]**2
c2 = 6*(w@(1/b)@w)      # integral of |x|^-2 in unit cube
j6 = 2*(w@(b**-3)@w)    # integral of |x|^-6 outside unit cube
assert abs(j6-2.509382711751076) < 1e-12

def sector(P, M):
    j = np.arange(M)-M//2
    R = M/2
    def part(p):
        k = (p-j+M//2)%M-M//2
        return j*j+k*k
    x,y,z = map(part,P)
    # d = (x+y+z)/2 - 9/4 = 1/4 + (x+y+z-5)/2
    freq = np.zeros(3*M*M+1,dtype=np.int64)
    xy = x[:,None]+y[None,:]
    for c in z:
        hist = np.bincount((xy+c-5).ravel())
        freq[:len(hist)] += hist
    assert freq.sum() == M**3 and freq[0] > 0
    a = np.flatnonzero(freq)
    e = .25 + a*.5
    f = freq[a]
    lo,hi = -1.,.25
    assert (f/(e-lo)).sum() < R*c2
    for _ in range(58):
        t = (lo+hi)*.5
        if np.sum(f/(e-t)) < R*c2:
            lo=t
        else:
            hi=t
    assert abs(np.sum(f/(e-t))-R*c2)<1e-9
    return t, np.sum(f/(e-t)**2), np.sum(2*f/(e-t)**3)

print("M  delta_omega  scaled_shift  log_weight_secant_error")
err=[]
for M in (13,25,49,97,193):
    za,da,dda = sector((3,0,0), M)
    zb,db,ddb = sector((1,2,2), M)
    beta=.875
    diff = za-zb
    assert diff < 0
    scaled = -diff*(M/2)**2*da/(3*j6)
    logw = -beta*diff-2*np.log((2.25-za)/(2.25-zb))-np.log(da/db)
    residual = logw/diff - (2/(2.25-za)-beta-dda/da)
    print(M, "%.8g %.7g %.6g"%(diff,scaled,residual))
    err.append((abs(scaled-1),abs(residual)))
assert np.all(np.diff(err,axis=0)<0)
assert err[-1][0]<0.05 and err[-1][1]<.003
