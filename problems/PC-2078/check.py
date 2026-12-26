"""Period three phases and dephased variance on a square with swap degeneracy."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from threadpoolctl import threadpool_limits

threadpool_limits(limits=1)
V = np.array([-1.02, .31, 1.67])
q = len(V)
for N in (5, 10, 20, 40):
    size = q*N
    energy, basis = eigh_tridiagonal(np.tile(V, N), np.ones(size-1))
    labels = set()
    for val in energy:
        M = np.eye(2)
        for x in V:
            M = np.array([[val-x, -1], [1, 0]]) @ M
        t = np.trace(M)/2
        if abs(t) <= np.cos(.1):
            angle = np.arccos(t)
            phase = np.pi/2+np.arctan((M[0, 0]-t)/np.sin(angle))
            index = (N*angle-phase)/np.pi
            assert abs(index-round(index)) < 1e-10
            # D(E) = prod(E-V_i) - sum(E-V_i). Critical points separate bands.
            D = np.poly1d(np.poly(V))-np.poly1d([3, -sum(V)])
            band = sum(val > x for x in D.deriv().r)
            key = (band, round(index))
            assert key not in labels
            labels.add(key)
    # Two observables. Both are centered separately at each cell position.
    cells = np.arange(size)//q
    profile = np.array([1., -.7, .35])[np.arange(size) % q]
    f = np.cos(np.pi*(cells+.5)/N)*profile
    g = np.sin(2*np.pi*cells/N)
    assert max(abs(f.reshape(N, q).sum(axis=0))) < 1e-12
    assert max(abs(g.reshape(N, q).sum(axis=0))) < 1e-12
    F = basis.T @ (f[:, None]*basis)
    G = basis.T @ (g[:, None]*basis)
    pairs = (energy[:, None]+energy).ravel()
    order = np.argsort(pairs)
    groups = np.split(order, 1+np.where(np.diff(pairs[order]) > 1e-10)[0])
    off, diag = 0., 0.
    for group in groups:
        i, j = np.divmod(group, size)
        for a, b in zip(i, j):
            row = F[a, i]*F[b, j] + .4*G[a, i]*F[b, j]
            diag += row[(i == a) & (j == b)][0]**2
            off += row[(i != a) | (j != b)] @ row[(i != a) | (j != b)]
    assert off > 0 and len(groups) <= size*(size+1)//2
    print(f"N={N:2d} verified phases={len(labels):3d} product diagonal={diag/size**2:.7f} "
          f"equal-energy off-diagonal={off/size**2:.7f}")
