from itertools import product
import numpy as np


# Exact finite support average over four independent, non-Gaussian clones.
rng = np.random.default_rng(9749)
x = rng.integers(-3, 5, size=(5, 4, 3))
w = np.array([1, 3, 1, 4, 2]) / 11
u = x - np.einsum("i,ijk->jk", w, x)
K = np.einsum("i,iej,ifk->efjk", w, u, u)
rhs = (K*K).sum(axis=(2, 3))
lhs = np.zeros_like(rhs)
for i, j, k, l in product(range(len(x)), repeat=4):
    z = ((x[i]-x[j]) * (x[k]-x[l])).sum(axis=1) / 2
    lhs += w[i]*w[j]*w[k]*w[l]*np.outer(z,z)
assert np.allclose(lhs, rhs, atol=1e-11, rtol=0)
print("four-clone block error", np.max(abs(lhs-rhs)))

# Direct graph test, one component, including a spatial mask.
L = 4
n = L**3
idx = np.arange(n).reshape((L,)*3)
eye = np.eye(n)
B = np.vstack([eye - eye[np.roll(idx,1,axis=j).ravel()] for j in range(3)])
D = B.T @ B
C = np.linalg.pinv(D, hermitian=True)
A = B @ C @ B.T
assert np.allclose(A @ A, A)
sig = (-1.)**np.indices(idx.shape).sum(axis=0).ravel() / np.sqrt(L)
H = np.outer(B @ sig, B @ sig)
assert np.isclose(np.trace(H), 12*n/L)
K = A + H
r = n-1
S = lambda T: np.sum(T*T)/r
assert np.isclose(S(K), 1+(24*n/L+144*(n/L)**2)/r)
assert 0 <= S(K)-S(H) <= 2*np.trace(K)/r
coords = np.indices(idx.shape).reshape(3,n).T
d = np.abs(coords[:,None,:]-coords[None,:,:])
far = np.tile((np.minimum(d,L-d)**2).sum(axis=2)>2, (3,3))
assert abs(np.sqrt(S(K*far))-np.sqrt(S(H*far))) <= 1+1e-12

for L in (4,8,16,32,64):
    x = 4*np.sin(np.pi*np.arange(L)/L)**2
    lam = (x[:,None,None] + x[None,:,None] + x[None,None,:]).ravel()[1:]
    if L == 4:
        assert np.allclose(np.sort(lam),np.linalg.eigvalsh(D)[1:])
    raw = np.mean(lam**-2)
    f = 1+(24*L**2+144*L**4)/(3*(L**3-1))
    print("L, raw/L, one population filtered, two populations filtered/L", L, raw/L, 1, f/L)
