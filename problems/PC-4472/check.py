"""Small finite checks for the scale score and normal tilt identities."""
from itertools import product
import numpy as np
from scipy.special import ndtr, ndtri, expit, roots_hermitenorm
from scipy.integrate import quad

# Three independent edge couplings on a triangle. A fixed field unrelated to
# this tilt ensures the observable has a term outside the rescaled family.
V = 3
mu, sigma = .27, .4
info = 2+(mu/sigma)**2
beta = .63
spin = np.array(list(product((-1,1),repeat=V)))
pairs = spin*np.roll(spin,-1,axis=1)


def compare(m):
    x,w = roots_hermitenorm(m)
    w = w/np.sqrt(2*np.pi)
    z = np.stack(np.meshgrid(x,x,x,indexing='ij'),axis=-1).reshape(-1,V)
    prob = np.einsum('i,j,k->ijk',w,w,w).ravel()
    score = (z*z-1+(mu/sigma)*z).sum(axis=1)/np.sqrt(V*info)
    assert abs(prob@score)<1.e-12 and abs(prob@(score**2)-1)<1.e-12
    J = mu+sigma*z
    dot = J@pairs.T

    def energies(h):
        U = (1+h/np.sqrt(V*info))*dot+.19*spin.sum(axis=1)
        mass = np.exp(beta*U)
        return (mass*U).sum(axis=1)/mass.sum(axis=1)/V

    s = 1.e-5
    direct = prob@(energies(s)-energies(-s))/(2*s)
    via_score = prob@(score*energies(0))
    print('quadrature order',m,'direct',round(direct,10),'score',round(via_score,10))
    assert abs(via_score-direct)<2.e-8


compare(16)
compare(25)
def phi(x):
    return np.exp(-x*x/2)/np.sqrt(2*np.pi)


for p in (.1,.45,.82):
    z0=ndtri(1-p)
    for a in (.25,1.7):
        shifted = quad(lambda z: phi(z-a),z0,np.inf)[0]
        assert abs(shifted-ndtr(ndtri(p)+a))<1.e-11
        assert abs(ndtr(ndtri(shifted)-a)-p)<1.e-11
    assert abs(quad(lambda z:z*phi(z),z0,np.inf)[0]-phi(z0))<1.e-11
    print('tail mass',p,'sharp response',round(phi(z0),8))
f=lambda z:expit(1.4*z-.25)
average=quad(lambda z: f(z)*phi(z),-np.inf,np.inf)[0]
response=quad(lambda z: z*f(z)*phi(z),-np.inf,np.inf)[0]
cut=ndtri(1-average)
difference=sum(quad(lambda z:abs(z-cut)*abs((z>cut)-f(z))*phi(z),a,b)[0]
               for a,b in ((-np.inf,cut),(cut,np.inf)))
assert 0<difference and abs(difference+response-phi(cut))<1.e-11
print('smooth profile deficit',round(difference,8))
