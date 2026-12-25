"""Score transport for a two-box law, and exact single-site averaging in an Anderson dimer."""
import numpy as np
from scipy.integrate import quad
# Density is 1/2 on [0,1] and [2,3]. Choose score derivative in the cdf coordinate.
def F(x):
    return (min(1.,max(0.,x))+min(1.,max(0.,x-2.)))/2
def h(y,w):
    return min(.5, min(abs(y-c) for c in (0,.5,1))/w)
for v in (10,30,70):
    n=v**3
    w=1/v
    t=1/n
    xs=sorted({-1,4}|{x+delta for x in (0,1,2,3) for delta in (-w,0,t,w)})
    # Quantile score perturbation has cdf F-t*h(F); verify its monotonicity.
    cdfs=np.array([F(x)-t*h(F(x),w) for x in xs])
    assert min(np.diff(cdfs))>=-1.e-13
    cost=sum(quad(lambda x:abs(F(x-t)-F(x)+t*h(F(x),w)),a,b,
                  epsabs=1e-16)[0] for a,b in zip(xs,xs[1:]))
    assert cost<=t*(w+t)+1.e-13
    print("volume",n,"rescaled transport %.6f, upper bound %.6f"%(n*cost,w+t))

# Conditional diagonal weight integrated over the dimer neighbor at either box.
# With first diagonal y, eigenvalue u requires second diagonal v=u-1/(u-y).
# Product of Jacobian with first-site mass equals 1/(u-y)^2.
for y in (-1.,.3,2.):
    for v in (.2,.7,2.3,2.8):
        es,P=np.linalg.eigh([[y,1.],[1.,v]])
        for u,p in zip(es,P[0]**2):
            assert abs(v-(u-1/(u-y)))<1.e-12
            assert abs(p*(1+(u-y)**-2)-(u-y)**-2)<1.e-12
            assert (u-y)**-2<=(abs(u)+3)**2+1e-12
print("Dimer frozen-site identities passed.")
