from math import exp, log, tanh, sqrt, pi
from fractions import Fraction as Q

q = Q(257,289)
a = float(q-Q(3,4))
def onset(p,k):
    return log(float(q-p)/a)/k
for k in (0.2,1,5):
    rows = [onset(p,k) for p in (Q(17,25),Q(1,2),Q(241,361),Q(5,9))]
    assert 0 < rows[0] < rows[2] < rows[1] and 0 < rows[3] < rows[1]
    H = lambda x:a*(x-(1-exp(-k*x))/k)
    lo,hi = 0.,100.
    for _ in range(70):
        x = (lo+hi)*.5
        if H(x) < .5:
            lo = x
        else:
            hi = x
    assert abs(H(hi)-.5)<1e-12
    lam = a*(1-exp(-k*hi))
    assert tanh((1+lam)*.2)>.2
    print('k %.1f onsets'%k, *(round(s,6) for s in rows), 'delay %.6f lambda %.6f'%(hi,lam))
# Check the Gaussian curvature factor by quadrature in z=(t-t_i)/sqrt(L).
k = 1.
for L in [10000.,1000000.]:
    dz = 0.001
    approx = 2*dz*sum(exp(-2*L*a*(i*dz/sqrt(L)-1+exp(-i*dz/sqrt(L)))) for i in range(-15000,15001))
    exact = 2*sqrt(pi/a)
    print('L %.0f scaled bracket %.7f limit %.7f'%(L,approx,exact))
    assert abs(approx/exact-1)<1/L
