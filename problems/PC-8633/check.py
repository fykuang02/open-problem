"""Equilibrium current, quasi-free derivative and scattering sign checks."""
from itertools import combinations
import numpy as np
from scipy.integrate import quad
from scipy.special import expit
from threadpoolctl import threadpool_limits

threadpool_limits(limits=1)
beta, mu = 1.7, .27
size = 5
dim = 2**size
a = np.zeros((size, dim, dim), complex)
for j in range(size):
    for x in range(dim):
        if x >> j & 1:
            a[j, x ^ (1 << j), x] = (-1)**((x % (1 << j)).bit_count())
n = [op.conj().T @ op for op in a]
v = .14
H = .3*n[2]+.4*n[0]@n[1]+v*n[3]-.07*n[4]-mu*sum(n)
for j, k, t in ((0, 1, 1), (1, 2, 1), (2, 0, np.exp(.9j)),
                (0, 3, .55), (1, 4, .42)):
    h = t*a[j].conj().T@a[k]
    H += h+h.conj().T
e, u = np.linalg.eigh(H)
p = np.exp(-beta*e)
thermal = (u*(p/p.sum())) @ u.conj().T
terminal = -1j*(H@n[3]-n[3]@H)
loop = 1j*(a[0].conj().T@a[1]-a[1].conj().T@a[0])
assert abs(np.trace(thermal@terminal)) < 1e-13
current = np.trace(thermal@loop).real
assert abs(current) > .01
print(f"equilibrium terminal current below 1e-13, loop current {current:.8f}")

# Test the derivative for a word with creations and annihilations interleaved.
rng = np.random.default_rng(8633)
one = np.linspace(-1, 1, size)
energy = sum(t*b.diagonal().real for t, b in zip(one, n))
number = sum(b.diagonal().real for b in n)
p = np.exp(-beta*(energy-mu*number))
p /= p.sum()
dp = beta*(number-p@number)*p
words = []
for j in range(4):
    f = rng.normal(size=size)+1j*rng.normal(size=size)
    words.append(np.tensordot(f/np.linalg.norm(f), a, axes=1))
word = [words[0], words[1].conj().T, words[2], words[2].conj().T,
        words[1], words[0].conj().T]
actual = dp @ np.linalg.multi_dot(word).diagonal()
marked = 0j
for i, j in combinations(range(len(word)), 2):
    rest = [z for k, z in enumerate(word) if k not in (i, j)]
    marked += ((-1)**(j-i-1)*(dp@(word[i]@word[j]).diagonal())
               *(p@np.linalg.multi_dot(rest).diagonal()))
assert abs(actual-marked) < 1e-13
print(f"marked-pair derivative {actual.real:.9f}, error below 1e-13")


def lead_current(bias, chemical):
    def integrand(x):
        a0, a1 = x-bias, x
        z0 = .5*(a0-1j*np.sqrt(max(0, 4-a0*a0)))
        z1 = .5*(a1-1j*np.sqrt(max(0, 4-a1*a1)))
        g = 1/(x-.12-.36*z0-.49*z1)
        trans = 4*.36*.49*z0.imag*z1.imag*abs(g)**2
        return trans*(expit(-beta*(a0-mu-chemical))-expit(-beta*(a1-mu)))
    return quad(integrand, -2+max(bias, 0), 2+min(bias, 0),
                epsabs=2e-13, epsrel=2e-11)[0]/(2*np.pi)


assert abs(lead_current(.21, -.21)) < 1e-13
for h in (.02, .005, .001):
    dv = (lead_current(h, 0)-lead_current(-h, 0))/(2*h)
    dw = (lead_current(0, h)-lead_current(0, -h))/(2*h)
    assert abs(dv-dw) < .01*h and dv > 0
    print(f"h={h:.3f} voltage {dv:.9f} chemical {dw:.9f}")
