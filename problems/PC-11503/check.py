"""Test the physical-time identities on a cycle, then the scale equation."""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key] = "1"
from math import sqrt, hypot, log, asinh
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply


def verify(lam):
    # Complete reachable count-state generator. Negative occupancy is sleep.
    m,k,t = 9,4,2.
    start = (k,)+(0,)*(m-1)
    states = [start]
    idx = {start:0}
    row, col, weights = [], [], []
    for i,state in enumerate(states):
        transitions = []
        for x,a in enumerate(state):
            if a<=0:
                continue
            if a==1:
                z = list(state)
                z[x] = -1
                transitions.append((tuple(z),lam))
            for y in ((x-1)%m,(x+1)%m):
                z = list(state)
                z[x] -= 1
                z[y] = abs(z[y])+1
                transitions.append((tuple(z),a/2))
        for z,w in transitions:
            if z not in idx:
                idx[z] = len(states)
                states.append(z)
            row.extend([i, i])
            col.extend([idx[z], i])
            weights.extend([w,-w])
    Q = coo_matrix((weights,(row,col)),shape=(len(states),len(states))).tocsr()
    X = np.array(states)
    N,A,S = abs(X),np.maximum(0,X),(X<0).astype(float)
    assert np.array_equal(N,A+S)
    init = np.eye(1,len(states))[0]
    D = np.roll(np.eye(m),1,axis=0)/2+np.roll(np.eye(m),-1,axis=0)/2-np.eye(m)
    f = np.maximum(0.,1-abs(np.arange(m)-3)/2)
    # Gauss-Legendre integration of the drift and bracket against exact laws.
    drift = bracket = signed = 0.
    nodes, coeff = np.polynomial.legendre.leggauss(24)
    for s,w in zip(nodes+1,coeff):
        law = expm_multiply(Q.T*s,init)
        u = expm((t-s)*D)@f
        gamma = D@(u*u)-2*u*(D@u)
        drift -= w*((law@S)@(D@u))
        bracket += w*((law@A)@gamma)
        signed += w*((law@S)@(2*u*(D@u)))
    end = expm_multiply(Q.T*t,init)
    base = (expm(t*D)@f)[0]
    assert abs(end@N@f-k*base-drift)<1.e-11
    assert abs(end@N@(f*f)-k*base**2+signed-bracket)<1.e-11
    assert abs(drift) <= t*np.linalg.norm(D@f,1)
    print("sleep",lam,"states",len(states),
          "heat %.8f correction %.8f bracket %.8f" % (k*base,drift,bracket))


for lam in (.2,1.,4.):
    verify(lam)

for k,t in [(10**4,1.),(10**12,1.),(10**9,1.e4),(10**12,1.e12)]:
    b = log(k/sqrt(t))
    def rate(x):
        return x*asinh(x/t)-x*x/(hypot(t,x)+t)
    r = brentq(lambda x:rate(x)-b,0,10*sqrt(t)*(1+b))
    assert rate(.85*r)<=.85*b and rate(1.15*r)>=1.15*b
    print(f"k={k} t={t:g} radius {r:.5f} Gaussian comparison {sqrt(2*t*b):.5f}")
