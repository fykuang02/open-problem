"""Commensurate triangular tori: moments and spin spectral bounds."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigvalsh
from itertools import combinations, product

NN = [(1, 0), (0, 1), (-1, 1)]
NNN = [(1, 1), (2, -1), (1, -2)]
kvec = (2, 1, 3)
mvec = [(1, 0, 2), (0, 1, 2), (1, 1, 2)]


def torus(u, v):
    N = u[0]*v[1]-u[1]*v[0]

    def key(x, y):
        return ((x*v[1]-y*v[0]) % N, (y*u[0]-x*u[1]) % N)

    coords = {}
    for x, y in product(range(N), repeat=2):
        coords.setdefault(key(x, y), (x, y))
    assert len(coords) == N
    lookup = {k: i for i, k in enumerate(coords)}
    coords = np.array(list(coords.values()))
    states = np.fromiter((sum(1 << j for j in s)
                          for s in combinations(range(N), N//2)), dtype=np.int64)
    inverse = np.full(1 << N, -1, dtype=np.int64)
    inverse[states] = np.arange(len(states))
    spin = ((states[:, None] >> np.arange(N)) & 1)-.5
    bonds = []
    for weight, shell in ((1., NN), (.12, NNN)):
        for a, b in shell:
            for i, (x, y) in enumerate(coords):
                j = lookup[key(x+a, y+b)]
                bonds.append((i, j, weight, a, b))
    # Periodic images are counted with their multiplicity on small tori.
    row, col, values, diagonal = [], [], [], np.zeros(len(states))
    for i, j, w, _, _ in bonds:
        assert i != j
        diagonal += w*spin[:, i]*spin[:, j]
        r = np.flatnonzero(spin[:, i] != spin[:, j])
        row.append(r)
        col.append(inverse[states[r] ^ ((1 << i) | (1 << j))])
        values.append(np.full(len(r), w/2))
    H = coo_matrix((np.concatenate(values), (np.concatenate(row), np.concatenate(col))),
                   shape=(len(states),)*2).tocsr()+diags(diagonal)
    del row, col, values
    rng = np.random.default_rng(95461)
    E, V = eigsh(H, k=2, which="SA", tol=1.e-11, v0=rng.normal(size=len(states)))
    ground = V[:, 0]
    assert E[1]-E[0] > 1.e-7 and np.linalg.norm(H@ground-E[0]*ground) < 5.e-10
    # Total S+ verifies a singlet independently of spatial quantum numbers.
    raised = np.zeros(1 << N)
    for i in range(N):
        down = spin[:, i] < 0
        raised[states[down] | (1 << i)] += ground[down]
    assert np.linalg.norm(raised) < 1.e-8
    pair = 3*spin.T@((ground*ground)[:, None]*spin)
    assert abs(E[0]-sum(w*pair[i, j] for i, j, w, _, _ in bonds)) < 1.e-8
    print("N", N, "translations", u, v, "energy/site %.8f" % (E[0]/N))
    print("q  m0        m1        m3        gap_ub    weight_lb[0.1,2.5]  m0/N")
    star = []
    for a, b, d in [kvec]+mvec:
        if any((a*x+b*y) % d for x, y in (u, v)):
            continue
        theta = 2*np.pi*coords@np.array([a, b])/d
        # Ground state real. Average q and -q by separate cos/sin vectors.
        vec = (spin@np.stack([np.cos(theta), np.sin(theta)], axis=1))
        vec *= np.sqrt(3/N)*ground[:, None]
        assert np.linalg.norm(ground@vec) < 1.e-9
        wv = H@vec-E[0]*vec
        m0, m1 = (vec*vec).sum(), (vec*wv).sum()
        m3 = (wv*(H@wv-E[0]*wv)).sum()
        target = -2*sum(w*pair[i, j]*(1-np.cos(2*np.pi*(a*x+b*y)/d))
                        for i, j, w, x, y in bonds)/N
        assert abs(m1-target) < 1.e-8
        bound = max(0., (m1-.1*m0-m3/(2.5**2))/2.5)
        assert 0 < bound < m0 and m0*m0*m3 >= m1**3-1.e-9
        if d == 2:
            star.append(m1)
        label = "K  " if d == 3 else "M%d " % (1+mvec.index((a, b, d)))
        print(label, " ".join("%.7f" % x for x in (m0, m1, m3, m1/m0, bound, m0/N)))
        # QR-stabilized basis for polynomials of the squared excitation energy.
        # The two real quadratures form one vector in a doubled Hilbert space.
        def step(y):
            return H@y-E[0]*y
        basis = []
        y = vec/np.linalg.norm(vec)
        for _ in range(6):
            basis.append(y)
            y = step(step(y))
            for rep in range(2):
                for f in basis:
                    y = y-(f*y).sum()*f
            size = np.linalg.norm(y)
            if size < 1.e-8:
                break
            y = y/size
        Q = np.stack(basis, axis=2)
        flat = lambda y: y.reshape((-1, len(basis)))
        D = step(Q.reshape((len(states), -1)))
        O = flat(Q).T@flat(D)
        T = flat(D).T@flat(step(D))
        upper = [np.sqrt(eigvalsh(T[:j,:j], O[:j,:j])[0])
                 for j in range(1, len(basis)+1)]
        assert np.max(np.diff(upper), initial=0.) < 1.e-8
        assert abs(upper[0]**2-m3/m1) < 1.e-8
        print(" odd-moment gap upper bounds", " ".join("%.6f" % x for x in upper))
    assert star
    if len(star) == 3:
        assert abs(sum(star)/3+8*E[0]/(3*N)) < 1.e-8
        print("full M-star sum rule passed")


for U, V in [((2, 2), (-2, 4)), ((4, 1), (-2, 4)), ((3, 3), (-3, 3))]:
    torus(U, V)
