"""Finite signed-winding sums testing the resonance scale and Gaussian transform."""
from math import cos, exp, pi
for K in (30,90):
    ks = range(-6*K,6*K+1)
    weights = [exp(-pi*pi*(k/K)**2/6) for k in ks]
    for u in (0,1,2,4):
        target = exp(-3*u*u/8)
        for period in (-1,0,1):
            shift = 4*period + u/K
            c = sum(w*cos(pi*k*shift/2) for k,w in zip(ks,weights))/sum(weights)
            assert abs(c-target)<1e-12
        print(K, u, round(c,9))
