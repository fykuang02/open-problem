"""Moment check on a periodic two by two array with independent switches."""
import numpy as np
from itertools import product

states = np.array(list(product([0,1], repeat=4)), dtype=float)
u = np.array([1., -1., -1., 1.])
Q = np.outer(u,u)/4
assert np.allclose(Q@Q, Q)
assert np.allclose(np.fft.fft2(u.reshape(2,2)), [[0,0],[0,4]])
a = np.sum(states, axis=1)/4
r = states@u/4
off = 0.1
S = 0.4746
for on in (0.00135, 0.03, 0.5):
    G = np.zeros((16,16))
    for i,row in enumerate(states):
        for j,x in enumerate(row):
            G[i,i^(8>>j)] = off if x else on
        G[i,i] = -G[i].sum()
    p = np.prod(np.where(states==1,on,off)/(on+off),axis=1)
    assert np.allclose(G.T@p,0)
    # In this finite model s_i = u_i v, with dv/dt = -a v - S r.
    # m_d[i] = E[v^d 1_{state=i}] at stationarity
    m1 = np.linalg.solve(np.diag(a)-G.T,-S*r*p)
    m2 = np.linalg.solve(2*np.diag(a)-G.T,-2*S*r*m1)
    assert np.min(m2*p-m1*m1)>-1e-12
    A = a@(S*S*p+m2)+2*S*(r@m1)
    B = S*S + m2.sum()-A
    plastic_rate = S*(a@p) + r@m1
    diss = (a*a)@m2 + 2*S*((a*r)@m1) + S*S*((r*r)@p)
    assert abs(A-S*plastic_rate)<1e-12
    assert abs(on*B-off*A-2*diss)<1e-12
    assert m2.sum() < (2+off)*S*S/on
    # Exact resolvent of v correlation at Laplace parameter 1/T.
    # If T' is exponential with mean T, the time integral of the
    # projected plastic rate to T' is v(0)-v(T').
    for T in (1.,10.,100.):
        f = np.linalg.solve(np.eye(16)+T*(np.diag(a)-G),np.ones(16))
        g = np.linalg.solve(np.eye(16)-T*G,-T*S*r*f)
        cov = m2@f + m1@g
        increment = 2*(m2.sum()-cov)
        assert 0 <= increment <= 4*m2.sum()
    print('on %.5f, stress variance %.9g, projected increment at mean 100 %.9g'
          % (on, m2.sum(), increment))
# Finite box version of angular weight bound; synthetic modes only.
i,j = np.mgrid[1:113,1:113]
theta = np.arctan2(np.minimum(i,j),np.maximum(i,j))
q = 4*i*i*j*j/(i*i+j*j)**2
assert np.all(q*q+1e-13>=(4*theta/np.pi)**4)
print('off-axis exponent threshold', (2-0.75)/2, 'angle exponent', 0.75/4)
