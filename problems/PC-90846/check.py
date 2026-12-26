"""Check sector factors on a finite torus and evaluate the action integral independently."""
import numpy as np
from math import pi, cosh, acosh
from scipy.integrate import quad
from itertools import permutations

# Tensors use normalized Haar averaging. The finite torus tests the exact
# algebra before applying infinite-volume integral inequalities.
L=2
points=np.array(list(np.ndindex(L,L,L)))
M=len(points)
eps=.073
alpha=3.2
b=.8
def dispersion(P):return 2*(1-np.cos(2*pi*P/L)).sum(axis=-1)
omega=np.sqrt(1+.53*dispersion(points))
g=alpha*np.sqrt(eps/(2*omega))
gen=np.random.default_rng(310846)
for n in range(1,5):
    t=(M,)*n
    Y=gen.normal(size=t)+1j*gen.normal(size=t)
    Y=sum(Y.transpose(p) for p in permutations(range(n)))
    Y/=np.sqrt(np.mean(np.abs(Y)**2))
    shape=(M,)*(n+1)
    i=np.indices(shape)
    denom=dispersion(points[i].sum(axis=0))+b*eps*(n+1)
    pieces=[g[i[k]]*Y[tuple(np.delete(i,k,axis=0))] for k in range(n+1)]
    lhs=np.mean(abs(sum(pieces))**2/denom)/(n+1)
    direct=np.mean(abs(pieces[0])**2/denom)
    exch=np.mean((pieces[0].conj()*pieces[1]).real/denom)
    assert abs(lhs-direct-n*exch)<1.e-12
    # Spectator-dependent Hilbert-Schmidt bound, using the actual finite sum.
    a=b*eps*n
    f=1/(dispersion(points)+a)
    for P in points:
        H=np.sqrt(f[:,None]*f[None,:])/(dispersion(points[:,None,:]+points[None,:,:]-P)+a)
        assert np.mean(H**2)<=np.mean(f*f)**2*(1+1.e-13)
    print('sector %d direct %.8f exchange-total %.8f sum %.8f'%(n,direct,n*exch,lhs))
value=quad(lambda y: acosh(y**(-.25)),0.,1.,epsabs=1.e-12)[0]
assert abs(value-2/3)<1e-10
print('dimensionless integral %.9f prefactor %.9f'%(value,2048/(3*pi**4)))
for m in (100,1000,10000):
    lower=sum(acosh((m/i)**.25) for i in range(1,m+1))/m
    assert 0<lower<2/3
    print('right sum %d %.9f'%(m,lower))
