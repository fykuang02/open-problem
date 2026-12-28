"""Small deterministic checks for the band-center construction."""
from itertools import product
import numpy as np

for W in (0.8, 2., 8., 16.):
    side = 5
    sites = np.array(list(product(range(side),repeat=3)))
    dist = np.abs(sites[:,None,:]-sites).sum(axis=2)
    A = (dist == 1).astype(float)
    even = np.flatnonzero(sites.sum(axis=1)%2 == 0)
    odd = np.flatnonzero(sites.sum(axis=1)%2 == 1)
    w = 0.4*W
    T = A[np.ix_(even,odd)]
    S = w*np.eye(len(even))+T@T.T/w
    V = np.full(len(A),-w)
    V[even] = w
    for j,k in enumerate(even):
        value = 1/np.linalg.inv(S)[j,j]
        if value < 2*w:
            break
        S[j,j] -= 2*w
        V[k] = -w
    else:
        raise AssertionError("expected a crossing on the odd-sided cube")
    target = w-value
    assert -w < target < w
    sub = np.arange(len(A)) != k
    K = A[np.ix_(sub,sub)] + np.diag(V[sub])
    h = A[sub,k]
    eig = np.linalg.eigvalsh(K)
    gap = min(abs(eig))
    assert gap > 1.e-8
    assert abs(target-h @ np.linalg.solve(K,h)) < 1.e-9
    ell = min(gap/4,(W/2-abs(target))/(2*(1+24/gap**2)))
    for t in (-ell,0.,ell):
        y = np.linalg.solve(K-t*np.eye(len(K)),h)
        V[k] = t+h @ y
        assert abs(V[k]) < W/2
        E,U = np.linalg.eigh(A+np.diag(V))
        idx = np.argmin(abs(E))
        assert abs(E[idx]-t) < 1.e-10
        assert abs(U[k,idx]**2-1/(1+y @ y)) < 1.e-9
    print(f"W={W:g}, pivot={k}, gap={gap:.7g}, a(0)={target:.7g}, nearest selection passed")
for ratio in np.linspace(.0001,.9999,1000):
    surplus = 2*ratio**2/(1-ratio**2)
    loss = 1-(1+ratio**2)/(1+ratio)**2
    assert loss**2 <= 2*surplus
print("1000 pole checks passed")
