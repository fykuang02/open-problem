"""Box pinning, post-annihilation and shell checks."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np

for l in (2, 3, 5, 8):
    path = np.diag([1]+[2]*(l-2)+[1])-np.eye(l, k=1)-np.eye(l, k=-1)
    A = np.kron(path, np.eye(l))+np.kron(np.eye(l), path)
    coeff = sum(4/(j*j+k*k) for j in range(l) for k in range(l) if j+k)
    ratios = []
    for i in range(l*l):
        ix = np.delete(np.arange(l*l), i)
        gap = np.linalg.eigvalsh(A[np.ix_(ix, ix)])[0]
        assert gap > 0
        ratios.append(1/(gap*coeff*l*l))
    assert max(ratios) < 1
    print("side", l, "maximum sharp/predicted pinned constant", f"{max(ratios):.6f}")

# A 3 by 3 box entangled with a spectator of dimension three.
rng = np.random.default_rng(90836)
psi = rng.normal(size=(512, 3))+1j*rng.normal(size=(512, 3))
psi /= np.linalg.norm(psi)
v = np.zeros((9, 512, 3), complex)
for x in range(9):
    for f in range(512):
        if not (f >> x) & 1:
            v[x, f] = psi[f | (1 << x)]
p = np.sum(abs(psi)**2, axis=1)
count = np.array([x.bit_count() for x in range(512)])
left = np.linalg.norm(v[:, 1:])**2
assert abs(left-(p@count-p[count == 1].sum())) < 1.e-13
print("nonempty-record norm squared", f"{left:.9f}")
print("outer radius, log(radius) times two-direction gradient cost")
for m in (4, 16, 64, 256, 1024, 4096):
    # A max-norm shell of radius j has 4*(2*j+1) nearest edges to shell j+1.
    j = np.arange(1, m)
    cost = np.sum(4*(2*j+1)*(np.log1p(1/j)/np.log(m))**2)
    if m <= 64:
        u = np.abs(np.arange(-m, m+1))
        f = np.log(np.maximum(1, np.maximum.outer(u, u)))/np.log(m)
        direct = sum(np.sum(np.diff(f, axis=i)**2) for i in range(2))
        assert abs(cost-direct) < 1.e-12
    assert cost*np.log(m) <= 12*(1+1/np.log(m))
    print(m, f"{cost*np.log(m):.7f}")
