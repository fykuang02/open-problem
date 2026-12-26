"""Independent death-chain versus coherence evolution and scaled roots."""
import math
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.stats import binom

for n in [5, 15]:
    j = np.arange(n+1)
    h = j*(n+1-j)
    theta = 1-1/(n+1-j)
    Q = np.diag(-h) + np.diag(h[1:], -1)
    G = Q.astype(float)+np.eye(n+1)
    G[j[1:],j[:-1]] *= 1-1/(n+1-j[1:])**2
    for tau in [.01,.15,1.]:
        direct = expm(G*tau)@(j*(n-j))
        reduced = math.exp(tau)*theta*(expm(Q*tau)@h)
        assert np.max(abs(direct-reduced)) < 1e-11
    print(n, "coherence identity OK")

for p in [.6,.75]:
    leading = brentq(lambda s: s+p/(1-p)*math.expm1(-s), 1e-5, 10)
    print("p",p, "predicted scaled root %.8f"%leading)
    for n in [32,64,128,256]:
        j = np.arange(n+1)
        h = j*(n+1-j)
        theta = 1-1/(n+1-j)
        Q = (np.diag(-h)+np.diag(h[1:], -1))/n
        init = binom.pmf(j,n,p)
        def test(s):
            U = expm(Q*s)
            return init @ (np.exp(s/n)*theta*(U@h)-U@(theta*h))
        root = brentq(test, 0.01, 8)
        print("N", n, "scaled root %.8f  N times error %.8f"%(root, n*(root-leading)))
        assert abs(n*(root-leading)) < 50
