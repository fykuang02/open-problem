"""Independent finite calculations for the extinction exponents."""
import os
for var in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
    os.environ[var] = "1"
from itertools import product
from math import cos, pi, sin, sqrt, exp
import numpy as np
from scipy.optimize import brentq
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
from scipy.linalg import eigvals


def two(lam):
    def decay(s):
        return 2/(s+sqrt((s-2)*(s+2)))
    def equation(q):
        r = decay(2+2*lam-q)
        b = decay(2+2*lam-2*q)
        return 2*(r+2*lam*(b-r)/q)-(2-q)
    theta = brentq(equation,lam*1e-5,min(2,lam)*(1-1e-10))
    # Kill on exiting the interval of relative separations [0,m].
    m = 128
    a = np.zeros((2*m+1,2*m+1))
    a[0,0],a[0,1] = -2,2
    for i in range(1,m+1):
        a[i,i],a[i,i-1],a[i,m+i] = -2-2*lam,1,2*lam
        a[m+i,m+i] = -1-lam
        a[m+i,0 if i==1 else m+i-1] = .5
        if i<m:
            a[i,i+1],a[m+i,m+i+1] = 1,.5
    approx = -eigvals(a).real.max()
    assert abs(approx-theta)<1e-7
    print(f"two: lambda {lam:.2f} renewal {theta:.8f} killed {approx:.8f}")


def confined(k,lam):
    rho = cos(pi/k)
    h = np.array([sin(pi*j/k) for j in range(1,k)])
    stationary = 2*h*h/k
    initial = (k,)+(0,)*(k-2)
    states = [initial]
    idx = {initial:0}
    rows = []
    # Positive numbers are active counts, -1 is a sleeper.
    for q in states:
        jumps = []
        for x,r in enumerate(q):
            if r<=0:
                continue
            if r==1:
                u = list(q)
                u[x] = -1
                jumps.append((tuple(u),lam))
            for y in (x-1,x+1):
                if 0<=y<k-1:
                    u = list(q)
                    u[x] -= 1
                    u[y] = abs(u[y])+1
                    jumps.append((tuple(u), r*h[y]/(2*h[x])))
        for z,_ in jumps:
            if z not in idx:
                idx[z] = len(states)
                states.append(z)
        rows.append(jumps)
    size = len(states)
    mat = lil_matrix((size,size))
    for i,jumps in enumerate(rows):
        for z,rate in jumps:
            mat[i,idx[z]] += rate
            mat[i,i] -= rate
    b = mat.transpose().tolil()
    b[0,:] = 1
    rhs = np.zeros(size)
    rhs[0] = 1
    probs = spsolve(b.tocsr(),rhs)
    assert probs.min()>-1.e-10 and abs(probs.sum()-1)<1.e-9
    assert np.linalg.norm(mat.transpose()@probs)<1.e-9
    active = np.maximum(0,np.array(states))
    count = active.sum(axis=1)
    collision = ((active*(active-1))/stationary).sum(axis=1)
    mean = probs@count
    assert abs(probs@collision-(k-1)*mean)<1.e-8
    t = 1/64
    delta = (t/4)**3*exp(-4*t)*(1-exp(-lam*t/2))/32
    assert mean/k < 1-delta
    print(f"k {k} lambda {lam:g} states {size:4d} "
          f"active fraction {mean/k:.7f} upper {(1-rho)*mean:.7f}")


for lam in [.1,1.,5.]:
    two(lam)
    for k in range(3,8):
        confined(k,lam)
