"""Independent checks on a Gaussian contraction and the spectral padding step."""
from math import factorial, exp, pi
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import expm

# The integrated sum over singletons and pairs equals exponential coefficients.
t=1.37
x,w=leggauss(44)
x=(x+1)*t/2; w=w*t/2
K=np.exp(-(x[:,None]-x[None,:])**2)
J=w@K@w
v=[1.,t]
for n in range(2,11):
    v.append(t*v[-1]+(n-1)*J*v[-2])
    c=sum(t**(n-2*k)*(J/2)**k/(factorial(n-2*k)*factorial(k)) for k in range(n//2+1))
    assert abs(c-v[-1]/factorial(n))<1e-11
print('pair integral %.8f order-ten coefficient %.9f'%(J,c))
# Signs of free and response contractions in a single vacuum mode.
# Truncation is used only to compare the two ways of evaluating the commutator.
z=np.diag([1.,-1.]); h=np.array([[.2,.5],[.5,-.1]])
L=20
a=np.diag(np.sqrt(np.arange(1,L)),1)
B=lambda s:a*np.exp(-1j*s)+a.T*np.exp(1j*s)
O=np.kron(z,np.eye(L)); D=np.kron(np.eye(2),B(.1))
U=np.eye(2*L,dtype=complex); deriv=U*0
for s in [.4,.7,.95]:
    H=np.kron(h,np.eye(L))+np.kron(z,B(s))
    V=expm(-.07j*H)
    c=2j*np.sin(s-.1)
    # Integrate derivative with a scalar-commutator insertion.
    from scipy.linalg import expm_frechet
    dV=expm_frechet(-.07j*H,-.07j*c*O,compute_expm=False)
    deriv=dV@U+V@deriv
    U=V@U
A=U.conj().T@O@U
rhs=U.conj().T@O@deriv-U.conj().T@deriv@A
assert np.linalg.norm((D@A-A@D-rhs)[:,:3])<1.e-10
print('three-pulse response identity on low columns passed')
# A nonnegative fourth-order zero of a trigonometric spectrum. Hard truncation
# can make it negative. Adding the omitted absolute Fourier mass restores it.
p=np.linspace(-pi,pi,1501)
s=(1-np.cos(p))**2
hard=1.5-2*np.cos(p)
assert abs((hard+.5*np.cos(2*p)-s)).max()<1.e-12
assert hard.min()<0 and (hard+.5).min()>-1.e-13
print('raw and padded spectral minima %.5f %.5f'%(hard.min(),(hard+.5).min()))
for d,beta in [(1,4),(2,7),(3,10)]:
    power=(1+beta-d)/(beta-2*d)
    assert abs(1+power*d+(power-1)*(d-beta))<1e-10
    print('d=%d beta=%d polynomial exponent %.6f'%(d,beta,power))
