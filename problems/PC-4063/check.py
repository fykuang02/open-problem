"""Midpoint quadrature on test circle densities; numerical check only."""
from math import pi,exp,cos,sin,fsum,log
steps=16384
t=[pi*(i+0.5)/steps for i in range(steps)]
c=[cos(x) for x in t]
def factors(w):
    z=fsum(w)
    return (fsum(wi*ci for wi,ci in zip(w,c))/z,
            fsum(wi*(1-ci*ci) for wi,ci in zip(w,c))/z)
for u in (.001,.1,1.,3.,40.,100.):
    M,_=factors([exp(-u*x*x/2) for x in t])
    # exp(u cos(t)) has (log q)'' >= -u.
    m,v=factors([exp(u*(a-1)) for a in c])
    assert 0<m<M<1
    assert abs(m-u*v)<2e-12
    assert m*m/(1-m*m)<u
    print("curvature, envelope, test moment",u,round(M,8),round(m,8))
for k in range(-500,501):
    x=k/1000
    assert log(1+x)>=x-x*x-1e-15
print("conditional exponential scalar inequality grid passed")
