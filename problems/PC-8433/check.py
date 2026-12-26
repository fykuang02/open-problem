"""Finite-state derivative checks, no time stepping. Uses NumPy."""
import numpy as np
from numpy.polynomial.legendre import leggauss

rng = np.random.default_rng(8433)
left, right, g = .9, 1., 1.3
r = left/right
n = np.arange(-6, 7)
weights = r**n
v = rng.uniform(-3, 3, len(n))
kappa = .12
u, w = leggauss(120)
s, wt = ((1+u)/2)[:, None], (w/2)[:, None]


def deriv(z, eps):
    return -1j*(g*abs(z)**2*z+eps*(v*z+left*np.r_[z[1:], 0]+right*np.r_[0, z[:-1]]))


def bonds(z, dz):
    rho = abs(z)**2
    drho = 2*(z.conj()*dz).real
    c = z[:-1].conj()*z[1:]
    dc = dz[:-1].conj()*z[1:]+z[:-1].conj()*dz[1:]
    return rho, drho, c, dc


def vals(x):
    y = 1+x
    a = (kappa/3)*y**(-2/3)
    b = -2*a/(3*y)
    c = -5*b/(3*y)
    e = np.exp(kappa*(y**(1/3)-1))
    return (x*e, e*(1+x*a), e*(2*a+x*(b+a*a)),
            e*(3*(b+a*a)+x*(c+3*a*b+a**3)))


def verify(z):
    rho, drho, c, dc = bonds(z, deriv(z, 1))
    scale = 1+np.max(rho)
    assert abs(weights @ drho) < 1.e-11*scale**2
    dH = weights @ ((v+g*rho)*drho)+2*left*(weights[:-1] @ dc.real)
    assert abs(dH) < 1.e-10*scale**2
    assert abs(drho.sum()-2*(left-right)*c.imag.sum()) < 1.e-11*scale**2
    h, hp, _, _ = vals(rho)
    x = s*rho[:-1]+(1-s)*rho[1:]
    dx = s*drho[:-1]+(1-s)*drho[1:]
    _, _, h2, h3 = vals(x)
    D = (wt*h2).sum(axis=0)
    dD = (wt*h3*dx).sum(axis=0)
    assert np.max(abs(D*(rho[:-1]-rho[1:])-hp[:-1]+hp[1:])) < 1.e-9
    ww = weights[:-1]
    energy = weights @ h
    correction = 2*left/g*ww @ (D*c.real)
    ratio = abs(correction)/energy
    assert ratio < .5
    direct = weights @ (hp*drho)+2*left/g*ww @ (D*dc.real+dD*c.real)
    B = -(v[:-1]-v[1:])*c.imag
    B += (1j*(right*np.r_[0, z[:-2]].conj()*z[1:]
              -left*z[:-1].conj()*np.r_[z[2:], 0])).real
    corrected = 2*left/g*ww @ (D*B+dD*c.real)
    assert abs(direct-corrected) < 1.e-9*energy
    return ratio


ratios = []
for factor in (1, 4, 8):
    for _ in range(12):
        z = factor*(rng.normal(size=n.size)+1j*rng.normal(size=n.size))
        z[4] = 1j*z[5]
        z[8] = z[9] = 0
        ratios.append(verify(z))
print('gauge, energy, norm and corrected derivative checks', len(ratios))
print('maximum sampled relative correction', round(max(ratios), 8))


def drift(z, eps):
    y, dy, c, dc = bonds(z, deriv(z, eps))
    j = len(z)//2
    def dquotient(i):
        d = y[i]-y[i+1]
        dd = dy[i]-dy[i+1]
        return dc.real[i]/d-c.real[i]*dd/d**2
    return dy[j]+eps*2/g*(left*dquotient(j)-right*dquotient(j-1))


z = .1*(rng.normal(size=n.size)+1j*rng.normal(size=n.size))
z[len(n)//2] = 1.
coeff = []
for eps in (.1, .05, .025, .0125):
    v2 = drift(z, eps)/eps**2
    coeff.append(v2)
    print('epsilon', eps, 'corrected central action drift/epsilon^2', round(v2, 8))
assert max(coeff)-min(coeff) < 1.e-11 and abs(coeff[0]) > 1.e-6

# Verify mixed scalings and a nested contraction at a nonzero gauge exponent.
hop = np.sqrt(left*right)
K = np.diag(v)+hop*(np.diag(np.ones(len(n)-1), 1)+np.diag(np.ones(len(n)-1), -1))
energies, modes = np.linalg.eigh(K)
centers = n[np.argmax(abs(modes), axis=0)]
alpha = weights**(-.5)
a = r**(-centers/2)
# Cubic vector field in gauge coordinates.
tensor = np.einsum('j,ja,jb,jc,jd->abcd', g/weights, modes, modes, modes, modes)
# Build the same tensor directly in fully scaled and in mixed coordinates.
out = modes*a[None, :]/alpha[:, None]
inp = modes*alpha[:, None]/a[None, :]
fully = g*np.einsum('ja,jb,jc,jd->abcd', out, inp, inp, inp)
mixed = g*np.einsum('ja,jb,jc,jd->abcd', modes, modes, inp, inp)


def con(A, x, y, z):
    return np.einsum('ijkl,j,k,l->i', A, x, y.conj(), z)


z = rng.normal(size=n.size)+1j*rng.normal(size=n.size)
z /= np.linalg.norm(z)
b = a*z
source = modes[0]+.4j*modes[-1]
for index in range(2):
    plain = con(tensor, z, z, z)
    scaled = con(fully, b, b, b)
    both = con(mixed, z, b, b)
    assert np.allclose(scaled, a*plain, atol=1.e-10, rtol=1.e-10)
    assert np.allclose(plain, both, atol=1.e-10, rtol=1.e-10)
    plain5 = con(tensor, z, con(tensor, z, z, z), z)
    mixed5 = con(mixed, z, con(fully, b, b, b), b)
    assert np.allclose(plain5, mixed5, atol=1.e-10, rtol=1.e-10)
    assert np.allclose(con(mixed, source, b, b), con(tensor, source, z, z),
                       atol=1.e-10, rtol=1.e-10)
    if index == 0:
        E = energies
        den = E[:, None, None, None]-E[None, :, None, None]+E[None, None, :, None]-E[None, None, None, :]
        multiplier = np.divide(1., den, out=np.zeros_like(den), where=abs(den)>1.e-9)
        tensor *= multiplier
        fully *= multiplier
        mixed *= multiplier
print('fully scaled, mixed, boundary and nested tensor identities passed')
