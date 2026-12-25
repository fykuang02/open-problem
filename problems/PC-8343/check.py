"""One-dimensional Haar compression test for an isotropic spectral tail."""
from math import exp,log
from scipy.integrate import quad
D=16
def moment(z,s):
    # Compress diag(1-z,z/(D-1),...,z/(D-1)) to a Haar two-plane.
    def density(y):
        x=exp(y)
        beta=(D-1)*(D-2)*x*(1-x)**(D-3)
        small=z/(D-1)
        large=small+(1-z-small)*x
        w=D*(small+large)/2
        R=4*small*large/(small+large)**2
        return w*R**s*beta*x
    b=log(z/(D-1))
    return quad(density,b-50,b,epsabs=1e-100)[0]+quad(
        density,b,0,epsabs=1e-100,epsrel=1e-10)[0]
for s in (0,1,2,3,4,6):
    ratios=[]
    for j in [4,8,12,16]:
        z=10.**(-j)
        scale=z**min(s,3)*(1-log(z) if s==3 else 1)
        ratios.append(moment(z,s)/scale)
    assert abs(ratios[-1]/ratios[-2]-1)<0.08
    if not s:assert max(abs(x-1) for x in ratios)<1e-8
    print('s',s,'scaled ratios',*(format(x,'.6g') for x in ratios))
