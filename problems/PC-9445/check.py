"""Open Hubbard trace. Test the Ward identity including its boundary term."""
import numpy as np
from scipy.sparse import csr_matrix, eye

L, U = 4, 2.3
N = 1 << (2*L)
I = eye(N, format="csr", dtype=complex)


def destroy(k):
    c = [a for a in range(N) if a >> k & 1]
    row = [a ^ (1 << k) for a in c]
    s = [(-1)**((a & ((1 << k)-1)).bit_count()) for a in c]
    return csr_matrix((s, (row, c)), shape=(N, N), dtype=complex)


def comm(a, b):
    return -1j*(a @ b - b @ a)


def pair(a, b):
    return np.einsum('ij,ji->', a, b)/N


def cumul(w, x, y, z):
    return (pair(w @ x, y @ z)-pair(w, x)*pair(y, z)
            -pair(w, y)*pair(x, z)-pair(w, z)*pair(x, y))


up = [destroy(2*j) for j in range(L)]
dn = [destroy(2*j+1) for j in range(L)]
p = [a.getH() @ b for a, b in zip(up, dn)]
X = [(a+a.getH())/2 for a in p]
Y = [(a-a.getH())/(2j) for a in p]
num = lambda c: [a.getH() @ a for a in c]
Z = [(a-b)/2 for a, b in zip(num(up), num(dn))]
V = sum((a-I/2) @ (b-I/2) for a, b in zip(num(up), num(dn)))
hop = lambda c: sum(a.getH() @ b for a, b in zip(c, c[1:]))
h, d = hop(up)+hop(dn), hop(up)-hop(dn)
H, J = -h-h.getH()+U*V, (d-d.getH())/(2j)
B = sum(X[i] @ Y[j]-Y[i] @ X[j] for i in range(L) for j in range(i+1, L))
Q = J + U*B
assert np.max(np.abs((comm(H, Q)-comm(-h-h.getH(), J)).toarray())) < 1.e-12
BJ = [[comm(J, a).toarray() for a in row] for row in [X, Z]]
X, Y, Z = [[a.toarray() for a in row] for row in (X, Y, Z)]
Q = Q.toarray()
e, u = np.linalg.eigh(H.toarray())
chi = 1/8
for t in (.31, 1.23):
    prop = (u*np.exp(1j*e*t)) @ u.conj().T
    evolve = lambda a: prop @ a @ prop.conj().T
    xt, yt, zt = [[evolve(a) for a in row] for row in (X, Y, Z)]
    for x, y, z in [(0, 2, 1), (1, 2, 3)]:
        f = lambda i, j: pair(X[i], xt[j])/chi
        s = lambda j, i: sum(np.sign(j-r)*f(i, r) for r in range(L))
        k = 0j
        for i in range(L):
            k += np.sign(z-i)*sum(cumul(X[x], X[y], a[i], a[z]) for a in (xt, yt))
            k -= np.sign(x-i)*cumul(X[i], Z[x], X[y], zt[z])
            k -= np.sign(y-i)*cumul(X[x], X[i], Z[y], zt[z])
        wick = chi**2*(f(x, z)*(1+s(z, y))-f(y, z)*(1-s(z, x)))
        curr = (pair(BJ[0][x] @ X[y]+X[x] @ BJ[0][y], zt[z])
                + pair(X[x] @ X[y], evolve(BJ[1][z])))/U
        ends = pair(X[x] @ X[y], comm(Q, zt[z])-evolve(comm(Q, Z[z])))/U
        assert abs(k + wick + curr + ends) < 1.e-10
        print("t %.2f xyz %d%d%d  connected %.7f  Wick %.7f  current %.7f  edge %.7f" %
              (t, x, y, z, k.real, wick.real, curr.real, ends.real))
# Smooth unit-mass example S=tanh, F=sech^2/2
u = np.linspace(0., 16., 50001)
f = .5/np.cosh(u)**2
diagonal = -2*f*np.tanh(u)
vals = np.cumsum((diagonal[1:]+diagonal[:-1])*np.diff(u)/2)
assert np.max(np.abs(-2*vals-np.tanh(u[1:])**2)) < 1.e-7
print("Ward and inversion tests PASS")
