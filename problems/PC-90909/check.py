"""Hermite tests for the rotation example and its time integral."""
from math import comb, sqrt
import numpy as np
from scipy.linalg import expm
from numpy.polynomial.legendre import leggauss


def rotation(d):
    t = np.sqrt((d-np.arange(d))*(np.arange(d)+1.0))
    L = np.diag(t,-1) - np.diag(t,1)
    Q = np.diag([0.]+[1.]*d)
    A = Q@L@Q
    h = np.arange(d+1,dtype=float)
    h /= np.linalg.norm(h)
    time = 1.21
    rhs = expm(time*A)@h
    z, w = leggauss(32)
    for s, weight in zip((z+1)*time/2,w*time/2):
        rhs += weight*expm((time-s)*L)@(L-A)@expm(s*A)@h
    assert np.linalg.norm(rhs-expm(time*L)@h) < 1e-12
    # Transposed generator on the backward test. Check all matrix elements.
    assert np.allclose(A.T,-A) and np.allclose(Q@A,A)
    # Independent coefficient check of L on a point by normalized Hermite recursion.
    def herm(x):
        p = [1.,x]
        for i in range(1,d):
            p.append((x*p[-1]-sqrt(i)*p[-2])/sqrt(i+1))
        return np.array(p)
    x,y = 0.7,-0.31
    u,v = herm(x),herm(y)
    expect = y*np.sqrt(np.arange(d,-1,-1))*np.r_[u[-2::-1],0]*v
    expect -= x*np.sqrt(np.arange(d+1))*u[::-1]*np.r_[0,v[:-1]]
    assert np.max(abs((u[::-1]*v)@L-expect)) < 1e-12


for d in (1,2,5,11,20):
    rotation(d)
print("Rotation at degrees 1,2,5,11,20: generator and Dyson tests passed")
print("degree   sqrt(d)*component^2   squared norm of PLv    d*series term")
for d in (1,3,9,31,101,1001,10001,100001):
    l = d//2
    j = np.arange(1,d+1,dtype=float)
    t = np.sqrt((d+1-j)*j)
    v = np.r_[1.,np.cumprod(t[1::2]/t[2::2])]
    v /= np.linalg.norm(v)
    if l:
        assert np.max(abs(t[1::2]*v[:-1]-t[2::2]*v[1:])) < 1e-9
    k = np.arange(l+1)
    b = np.r_[1.,np.cumprod((2*k[1:]-1)/(2*k[1:]))]
    for i in (0,min(l,20)):
        assert abs(b[i]-comb(2*i,i)/4**i)<1e-14
    assert abs(v[0]**2/b[-1]*sum(b[::-1]/((2*k+1)*b))-1)<1e-10
    obs = d*v[0]**2
    print(f"{d:6d} {sqrt(d)*v[0]**2:18.8f} {obs:21.8f} {d*d**(-1.5)*obs:19.8f}")
