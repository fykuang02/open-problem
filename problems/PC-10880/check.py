"""Checks for the SU(2) comparison and the translation kernel."""
import numpy as np
from scipy.special import ive, j1, roots_chebyu, eval_chebyu, hyp0f1

beta = 2.
rng = np.random.default_rng(701)


def chars(r, number, theta):
    dim = np.arange(1, number+1)
    coeff = (ive(dim, 2*r)/ive(1, 2*r))**4
    return (dim*coeff) @ eval_chebyu(dim[:, None]-1, theta[None, :]), coeff


def plaquette(u, n):
    x, w = roots_chebyu(3*n)
    w = w*2/np.pi
    z, a = chars(beta, n, x)
    density, b = chars(u, n, x)
    avg = np.dot(w*density, z)
    assert abs(avg-np.sum(np.arange(1, n+1)**2*a*b)) < 1e-10
    return np.dot(w*density, (z/avg-1)**2)


for u in (12., 24., 48., 96., 192.):
    v = plaquette(u, 96)
    assert abs(v-plaquette(u, 64)) < 2e-10
    print('u %3g    relative variance %.9f   scaled %.6f' % (u, v, v*u*u))

# The kernel is evaluated even at differences outside the spin ball.
u = 8.
A = (u+beta)**2
B = u*beta
x = rng.normal(size=(18, 4))*1.25
r2 = ((x[:, None]-x[None, :])**2).sum(-1)
assert np.max(B*r2) > A
argument = A-B*r2
direct = np.empty_like(r2)
positive = argument >= 0
direct[positive] = hyp0f1(2, argument[positive])
z = 2*np.sqrt(-argument[~positive])
direct[~positive] = 2*j1(z)/z
direct /= hyp0f1(2, A)
mix = np.zeros_like(direct)
term = 1/hyp0f1(2, A)
for k in range(70):
    mix += term*hyp0f1(k+2, -B*r2)
    term *= A/((k+1)*(k+2))
assert abs(mix-direct).max() < 1e-12
assert np.linalg.eigvalsh(direct).min() > 0.
print('18 translated arguments, Bessel and sphere mixture matched')

# Leading mixed term in the two-copy edge log weight.
def logZ(r):
    return 2*r+np.log(ive(1, 2*r)/r)


q = rng.normal(size=(200, 2, 4))
q /= np.linalg.norm(q, axis=-1, keepdims=True)
e = np.eye(4)[0]
for u in (40., 80., 160., 320.):
    cumulant = lambda v: logZ(np.linalg.norm(u*e+beta*v, axis=-1))-logZ(u)
    cross = cumulant(q.sum(1))-cumulant(q[:, 0])-cumulant(q[:, 1])
    lead = 2*beta**2/u * (q[:, 0, 1:]*q[:, 1, 1:]).sum(1)
    scaled = abs(cross-lead).max()*u**2/beta**3
    assert scaled < 10.
    print('u %3g    scaled max residual %.5f' % (u, scaled))
