"""Gauss sector on a short open cylinder, flux bits equal E+1/2."""
import os
for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[name] = "1"
from itertools import product, permutations
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply


def sector(length, width):
    bits = np.array([[(c >> j) & 1 for j in range(width)] for c in range(1 << width)])
    div = bits - np.roll(bits, 1, axis=1)
    ends = [sum(1 << j for j in range((x+1) % 2, width, 2)) for x in range(length+1)]
    labels, matter = [], []

    def column(x, incoming, axes, rings, ns):
        bg = (x+np.arange(width)) % 2
        if x == length-1:
            outs = [ends[-1]]
        else:
            outs = list(range(1 << width))
        n = bg + bits[outs, None, :] - bits[incoming] + div[None, :, :]
        for i, y in zip(*np.where(np.all((0 <= n) & (n <= 1), axis=-1))):
            if x == length-1:
                labels.append(tuple(axes+rings+[int(y)]))
                matter.append(np.concatenate(ns+[n[i, y]]))
            else:
                column(x+1, outs[i], axes+[outs[i]], rings+[int(y)], ns+[n[i, y]])

    column(0, ends[0], [], [], [])
    index = {label: i for i, label in enumerate(labels)}
    assert len(index) == len(labels)
    matter = np.array(matter)
    parity = np.array([(-1)**(x+y) for x in range(length) for y in range(width)])
    assert np.all(matter.sum(axis=1) == length*width//2)
    D = matter@parity
    dims = (len(D), len(D))
    blocks = []
    for axial in (True, False):
        row, col, vals = [], [], []
        for i, lab in enumerate(labels):
            for j, v in enumerate(lab):
                if (j < length-1) != axial:
                    continue
                for y in range(width):
                    z = index.get(lab[:j]+(v ^ (1 << y),)+lab[j+1:])
                    if z is not None:
                        row.append(i)
                        col.append(z)
                        vals.append(-0.5 if axial else -0.5*(-1)**y)
        H = sp.csr_matrix((vals, (row, col)), shape=dims)
        assert (H-H.T).nnz == 0
        blocks.append(H)
    cuts = []
    for x0 in range(1 << width):
        ids = np.array([i for i, z in enumerate(labels) if z[0] == x0], dtype=int)
        if not len(ids):
            continue
        lab = np.array([labels[i] for i in ids])
        left = lab[:, length-1]
        right = np.delete(lab, [0, length-1], axis=1)
        _, a = np.unique(left, return_inverse=True)
        _, b = np.unique(right, axis=0, return_inverse=True)
        cuts.append((ids, a.ravel(), b.ravel()))

    def entropy(psi):
        S = 0.
        for ids, a, b in cuts:
            A = np.zeros((a.max()+1, b.max()+1), dtype=complex)
            A[a, b] = psi[ids]
            p = np.linalg.eigvalsh(A@A.conj().T)
            p = p[p > 1.e-15]
            S -= p@np.log(p)
        return S

    return D, blocks, labels, matter, entropy, ends


from scipy.sparse.linalg import eigsh
from scipy.sparse.csgraph import connected_components


def row_minimum(L, y, v):
    row = []
    parity = (np.arange(L)+y) % 2
    for middle in product((0, 1), repeat=L-1):
        b = [y % 2, *middle, (y+L) % 2]
        n = parity+np.diff(b)+v
        if np.all((0 <= n) & (n <= 1)):
            row.append((middle, n@(1-2*parity)))
    if not row:
        return np.inf
    B = [[.19*d if x == z else -.5*(sum(a != b for a, b in zip(x, z)) == 1)
          for x, _ in row] for z, d in row]
    target = (0, 0) if L == 2 else (0, 2*(y % 2)-1, 0)
    if v != target:
        # Exact Sylvester test in hundredths for competing row patterns.
        shift = 50 if L == 2 else 70+20*(y % 2)
        A = [[19*d+shift if x == z else -50*int(sum(a != b for a, b in zip(x, z)) == 1)
              for x, _ in row] for z, d in row]
        for size in range(1, len(row)+1):
            det = 0
            for perm in permutations(range(size)):
                term = 1
                for i, j in enumerate(perm):
                    term *= A[i][j]*(-1)**sum(u > j for u in perm[:i])
                det += term
            assert det > 0
    return np.linalg.eigvalsh(B)[0]


def zero_branches(L, D, X, labels):
    best = 0.
    divs = []
    for y in range(4):
        energies = sorted((row_minimum(L, y, v), v)
                          for v in product((-1, 0, 1), repeat=L))
        assert energies[1][0]-energies[0][0] > .15
        best += energies[0][0]
        divs.append(energies[0][1])
    frozen = []
    for q in map(list, zip(*divs)):
        opts = []
        for a in range(16):
            row = [(a >> j) & 1 for j in range(4)]
            if q == list(row-np.roll(row, 1)):
                opts.append(a)
        frozen.append(opts)
    vectors = []
    H = X+sp.diags(.19*D, format="csr")
    for rings in product(*frozen):
        ids = [i for i, x in enumerate(labels) if x[L-1:] == rings]
        eig, vec = np.linalg.eigh(H[ids, :][:, ids].toarray())
        assert abs(eig[0]-best) < 1.e-12 and eig[1] > eig[0]+.1
        w = np.zeros(len(D))
        w[ids] = abs(vec[:, 0])
        assert np.linalg.norm(H@w-eig[0]*w) < 1.e-10
        vectors.append(w)
    print("zero-alpha minimizing vertical masks", frozen, "multiplicity", len(vectors))
    return sum(vectors)/np.sqrt(len(vectors)), vectors[-1]


def main(L):
    W = 4
    D, (X, Y), labels, matter, entropy, ends = sector(L, W)
    N = L*W
    init, final = .19, -.4
    grid = (0., .25, .5, .75, 1.)
    print("L", L, "W", W, "Gauss dimension", len(D))
    assert connected_components(X+Y, directed=False, return_labels=False) == 1
    coherent, pinned = zero_branches(L, D, X, labels)
    print("a   E0/N      gap     C0    chiD   Gx       Gy       Y/N     S0/W")
    preps = {}
    start = np.random.default_rng(3635).normal(size=len(D))
    for a in grid:
        H = X+a*Y+sp.diags(init*D, format="csr")
        if a == 0.:
            gs = coherent
            eig = [gs@(H@gs)]*2
        else:
            eig, vec = eigsh(H, k=2, which="SA", v0=start, tol=1.e-12)
            gs = vec[:, 0]
        p = gs**2
        assert np.linalg.norm(H@gs-eig[0]*gs) < 1.e-9
        shift = matter-p@matter
        cov = (shift.T*p)@shift
        gx = np.mean(np.diag(cov, k=W))
        gy = np.mean([cov[j, j-j%W+(j+1)%W] for j in range(N)])
        chi = p@(D-p@D)**2/N
        preps[a] = gs
        print(f"{a:.2f} {eig[0]/N:.6f} {eig[1]-eig[0]:.6f} {.5+p@D/N:.5f} {chi:.5f}",
              f"{gx:+.5f} {gy:+.5f} {gs@(Y@gs)/N:+.5f} {entropy(gs)/W:.5f}")
    print("prep dyn  var/N   Cmin   Cmax   range   Fmax    S_end/W")
    rows = {}
    for a, gs in list(preps.items())+[(0., pinned)]:
        for b in sorted({a, 0., 1.} if a in (0., 1.) else {a}):
            if gs is pinned and b == 0.:
                continue
            H = X+b*Y+sp.diags(final*D, format="csr")
            q = (final-init)*D*gs+(b-a)*(Y@gs)
            rate = np.linalg.norm(q-gs*(gs@q))**2/N
            assert abs(rate-np.linalg.norm(H@gs-gs*(gs@(H@gs)))**2/N) < 1.e-10
            states = expm_multiply(-1j*H, gs, start=0., stop=12., num=121)
            assert np.max(abs(np.sum(abs(states)**2, axis=1)-1)) < 1.e-10
            C = .5+np.abs(states[30:])**2@D/N
            F = abs(states[30:]@gs)**2
            tag = "pin0" if gs is pinned else f"{a:.2f}"
            rows[tag, b] = np.array([np.ptp(C), F.max(), rate, entropy(states[-1])/W])
            print(f"{tag} {b:.2f} {rate:.5f} {C.min():.5f} {C.max():.5f} {np.ptp(C):.5f}",
                  f"{F.max():.6f} {entropy(states[-1])/W:.5f}")
    for tag in ("0.00", "pin0"):
        z, p, h, g = rows["0.00", 0.], rows["1.00", 0.], rows[tag, 1.], rows["1.00", 1.]
        print("baseline", tag, "range, Fmax, rate, S_end/W")
        for label, values in [("preparation", (p-z+g-h)/2), ("evolution", (h-z+g-p)/2),
                              ("interaction", g+z-p-h)]:
            print(label, *[f"{x:+.6f}" for x in values])


if __name__ == "__main__":
    for length in (2, 3):
        main(length)
