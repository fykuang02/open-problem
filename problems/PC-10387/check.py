"""Four-state activity design, floating-point illustration at fixed affinity."""
from math import asinh, sinh, exp, sqrt
from scipy.optimize import brentq, minimize_scalar

def optimum(G, zero, affinity=4.0):
    def current(t):
        x=exp(t)
        X=x+1/x
        scale=(X+2) if zero else 2*sqrt(2*X)
        def error(J):
            a=J*scale/2
            return 4*(asinh(a/sqrt(x))+asinh(a*sqrt(x)/G))-affinity
        return brentq(error,0,10)
    u=minimize_scalar(lambda t:-current(t),bounds=(-1.,20.),method='bounded')
    return current(u.x),exp(u.x)

limit=8/(3*sqrt(6))
print("sharp ratio %.10f"%limit)
for G in (1,2,10,100,10**4,10**7):
    B,x=optimum(G,False)
    Z,y=optimum(G,True)
    print("G=%8d  B/Z=%.9f  x(free)=%.6g  x(zero)=%.6g"%(G,B/Z,x,y))
    assert 1-1e-8 < B/Z < limit
assert abs(B/Z-limit)<.0001
assert abs(y-3)<.001 and abs(B-sinh(1)/sqrt(2))<.001
