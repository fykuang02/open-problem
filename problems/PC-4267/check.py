"""Upper rectangle bounds and independent finite matrix normalizations."""
import numpy as np
from fractions import Fraction as F

L, scale = 50000, 10**12
p, q = 400000, 314159   # p/q > 4/pi
# Upper sum for (4/pi)*integral 5 v^4 [1+(4/pi-1)v^4]/(1+v^6)^2.
total = 0
for i in range(L):
    j = i+1
    num = 5*p*j**4*(q*L**4+(p-q)*j**4)*L**4
    den = q*q*(L**6+i**6)**2
    total += (num*scale+den-1)//den
cap = F(total, scale*L)
assert cap < F(76551, 100000)
slope = F(653, 1000)
assert 1/(2*F(76551, 100000)) > slope
print(f"Upper rectangle certificate {float(cap):.10f}")
print(f"Admissible slope from rounded cap {1/(2*.76551):.9f}")
for eta in [F(1, 4), F(1, 16)]:
    print(f"charge exponent {float(eta):.5f} phase-only ceiling T/t {float(eta/(4*slope)):.8f}")

# One-particle trace-norm normalization, two spin species.
l = 8
V = l*l
eye = np.eye(V)
A = np.zeros((V, V))
for i, t in enumerate([.81, .46]):
    u = eye[:, np.roll(np.arange(V).reshape(l, l), 1, axis=i).ravel()]
    A += t*(u+u.T)
e = np.linalg.eigvalsh(A)
direct = 2*e[e > 0].sum()/V
c = np.cos(np.arange(l)*2*np.pi/l)
momentum = 2*abs(.81*c[:, None]+.46*c[None, :]).mean()
assert abs(direct-momentum) < 1e-13
print(f"Two-spin box norm per site {direct:.9f}")

# Full Fock trace on one interacting link: site then spin ordering.
c = np.zeros((4, 16, 16))
for i in range(4):
    for s in range(16):
        if s & (1 << i):
            c[i, s ^ (1 << i), s] = (-1)**((s % (1 << i)).bit_count())
n = c.transpose(0, 2, 1) @ c
B = c[0].T @ c[2]+c[1].T @ c[3]
hop = B+B.T
H = -hop + 8*(n[0] @ n[1] + n[2] @ n[3])
O = c[0].T @ c[1] @ c[3].T @ c[2]
beta = 1.2
E, U = np.linalg.eigh(H)
rho = (U*np.exp(-beta*E)) @ U.T
corr = np.trace(rho @ O)/np.trace(rho)
for x in [.3, .7]:
    G = np.diag(np.exp(-x*np.diag(n[0]-n[1])))
    inv = np.linalg.inv(G)
    D = -(np.cosh(x)-1)*hop
    X = G @ H @ inv
    assert np.allclose((X+X.T)/2, H+D)
    assert np.allclose(G @ O @ inv, np.exp(-2*x)*O)
    bound = np.exp(-2*x+beta*np.linalg.norm(D, 2))
    assert 0 < abs(corr) <= bound
    print(f"Link rotation {x:.1f} |correlation| {abs(corr):.9f} bound {bound:.9f}")
