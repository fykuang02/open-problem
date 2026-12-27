"""Verify the separatrix comparison used for a single block."""
from math import sin, cos, pi, sqrt, exp, log
import numpy as np
from scipy.integrate import solve_ivp

largest = 0.0
for delta in [1.e-3,1.e-6,1.e-9]:
    eps = delta/4
    T = .25 * log(1/(delta+eps))
    offset = 0.
    count = 0
    for q in [0., .003, .1, .9, pi, 5.2]:
        for E in [delta,-delta,0.]:
            k = 2*E + 4*sin(q/2)**2
            if k<0:
                continue
            for sign in [1.,-1.]:
                p = sign*sqrt(k)
                p0 = sign*2*sin(q/2)
                def rhs(t,x):
                    a,b,c,d,J,K = x
                    return (b+eps*cos(2*t),sin(a)+eps*sin(3*t),
                            d,sin(c),2*abs(sin(a/2))+abs(b),2*abs(sin(c/2))+abs(d))
                y = solve_ivp(rhs,[0,T],[q,p,q,p0,0.,0.],rtol=1e-11,atol=1e-13,
                              max_step=.03,method='DOP853')
                assert y.success
                a,b,c,d,J,K = y.y[:,-1]
                assert abs(a-c)+abs(b-d) <= exp(T)*(sqrt(2*delta)+2*eps)+1e-8
                assert K<=4*pi+1e-8
                assert J <= K + (exp(T)-1)*(sqrt(2*delta)+2*eps)+1e-8
                offset=max(offset,abs(J-K))
                largest=max(largest,J)
                count+=1
    print(f"delta={delta:g}, blocks={count}, duration={T:.4f}, max integrated difference={offset:.6f}")
print(f"largest integrated perturbed distance={largest:.6f}")
