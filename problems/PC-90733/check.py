"""Two particles per spin on an eight-site ring, no doubled edges."""
import numpy as np
from scipy.linalg import expm

L, beta, U = 8, 1.8, 3.0
states = [s for s in range(1 << L) if s.bit_count() == L//4]
d = len(states)
I, eye = np.eye(d), np.eye(d*d)


def hop(i, j):
    result = np.zeros((d, d))
    for k, s in enumerate(states):
        if s & (1 << j):
            z = s ^ (1 << j)
            if not z & (1 << i):
                sign = ((z % (1 << i)).bit_count() + (s % (1 << j)).bit_count())
                result[states.index(z | (1 << i)), k] = (-1)**sign
    return result


def first(X):
    return np.kron(X, I)


def both(X):
    return np.kron(X, X)


def total(X):
    return first(X)+np.kron(I, X)


def comm(X, Y):
    return X @ Y - Y @ X


n = [hop(i, i) for i in range(L)]
J = [both(a) for a in n]
N = [eye + J[i] - both(I-n[i]) for i in range(L)]
T = sum(hop(i, (i+1) % L) for i in range(L))
T = T+T.T
D = -U * sum(both(a-I/2) for a in n)
H = D-total(T)
assert np.allclose(H, U*L/4*eye-total(T)-U/2*sum(J+[both(I-a) for a in n]))
assert all(np.array_equal(N[i], total(n[i])) for i in range(L))
E, vec = np.linalg.eigh(H)
weights = np.exp(-beta*(E-E[0]))
rho = (vec * (weights/weights.sum())) @ vec.T


def avg(X):
    return (rho*X.T).sum()


bond = avg(first(hop(0, 1)))
lower = (3/16)*np.log1p(beta**2*np.exp(-beta*U)/2)/(4*beta)
assert bond > lower > 0
print(f"Ring oriented hop {bond:.8f} matching bound {lower:.8f}")
B = first(hop(0, 4))
for j in (4, 3, 2):
    t = hop(j, j-1)+hop(j-1, j)
    assert np.array_equal(comm(N[j], comm(H, N[j-1])), -total(t))
    swap = both(expm(.5j*np.pi*t))
    B = swap.conj().T @ B @ swap
assert abs(abs(avg(B))-bond) < 1e-12
print("Density decomposition, nested commutator and endpoint transport passed")
for j in range(1, 5):
    A = hop(0, j)
    f2 = avg(both(A))
    assert f2 > 0 and avg(first(A))**2 <= f2+1e-13
    print(f"distance {j} pair {2*f2:.9f} one-spin mean {avg(first(A)):.9f}")
# Time derivative with B to the right, in the interacting energy basis.
C = first(hop(0, 1))
j0, c0 = (vec.T @ X @ vec for X in (J[0], C))
gap = E[:, None]-E[None, :]
p = weights/weights.sum()
ds = 1e-5
diff = (p[:, None]*j0*c0.T*np.sinh(ds*gap)/ds).sum()
assert abs(diff-avg(comm(H, J[0]) @ C)) < 1e-9
print(f"Cut derivative {diff:.9f} checked")
