"""Check determinant and cosine identities on a finite loop quadrature."""
import numpy as np
from itertools import product
from math import pi

u = np.linspace(-1.4,1.4,11)
g = np.array(list(product(u,repeat=2)))
allowed = np.all(g[:,None,:] < g[None,:,:]+1,axis=2)
obs = np.cos(2*pi*g[:,0])
# Check the lower envelope used in the paper on a grid.
x = np.linspace(0,10,10001)
assert min(np.sinc(x)-(1-x*x)/2) > -2e-15
for a,tau in [(4,1),(64,.4),(125,1)]:
    # Coarse primitive discretization of the free closed bridge with trap.
    w = np.exp(-2*(g[:,0]-g[:,1])**2/tau - a*tau*np.mean(g**2,axis=1))
    w /= sum(w)
    K = np.sqrt(w[:,None]*w[None,:])*allowed
    def perron(t):
        m = (1+t*obs[:,None])*K
        vals,vecs = np.linalg.eig(m)
        j = np.argmax(abs(vals))
        return vals[j].real,vecs[:,j].real
    r,v = perron(0)
    # Reflection maps the right eigenvector to the left one.
    p = v*v[::-1]
    p /= sum(p)
    m = obs@p
    h = 1e-5
    derivative = (perron(h)[0]-perron(-h)[0])/(2*h*r)
    assert abs(m-derivative)<1e-8
    # det_2(I-zK) via traces and directly by finite determinant.
    z=.35
    estimate=0.
    power=K.copy()
    for j in range(2,37):
        power = power@K
        estimate -= np.trace(power)*z**j/j
    d = np.linalg.det(np.eye(len(K))-z*K)*np.exp(z*np.trace(K))
    assert abs(d-np.exp(estimate))<1e-12
    print(f"a={a} tau={tau} coarse cosine={m:.6f} derivative and trace checks OK")
