"""Gauss sector on a short open cylinder, flux bits equal E+1/2."""
import os
for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[name] = "1"
from itertools import product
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


def probe(w, L=2):
    D, (X, Y), labels, matter, entropy, ends = sector(L, w)
    H0 = X+Y+sp.diags(.84*D, format="csr")
    P = np.array([sum(v.bit_count() for v in z)-(L-.5)*w for z in labels])
    k = labels.index(tuple(ends[1:-1]+[2**w-1]*L))
    assert D[k] == L*w//2 and np.count_nonzero((P == P[k]) & (D == D[k])) == 1
    assert X[k].nnz == (L-1)*w and Y[k].nnz == L*w//2
    initial = np.zeros(len(D))
    initial[k] = 1.
    print("L", L, "W", w, "dimension", len(D), "initial polarization", int(P[k]))
    print("h     tmin  Cmin   tpeak  Cpeak  Fpeak  Smin/W Speak/W  depth FfromDip")
    grid = (0., .25, .5, .84, 1.25, 1.68, 2., 2.5, 3., 4., 6., 8., 12.)
    for h in grid if L == 2 else (0., .5, .84, 1.25, 1.68, 2., 3., 4.):
        H = H0 - sp.diags(h*P, format="csr")
        states = expm_multiply(-1j*H, initial, start=0., stop=6., num=241)
        p = np.abs(states)**2
        assert np.max(np.abs(p.sum(axis=1)-1)) < 2.e-10
        C = .5+p@D/(L*w)
        dips = np.flatnonzero((C[1:-1] <= C[:-2]) & (C[2:] > C[1:-1]))+1
        peaks = np.flatnonzero((C[1:-1] >= C[:-2]) & (C[2:] < C[1:-1]))+1
        m = int(dips[0])
        r = int(peaks[peaks > m][0])
        print(f"{h:5.2f} {m*.025:5.3f} {C[m]:.4f} {r*.025:5.3f} {C[r]:.4f} {p[r,k]:.4f}",
              f"{entropy(states[m])/w:.4f} {entropy(states[r])/w:.4f} {C[r]-C[m]:.4f} {p[m:,k].max():.5f}")
        if h in (0., .5, 1.68, 4.):
            late = expm_multiply(-1j*H, states[-1], start=0., stop=6., num=121)
            prob = abs(late)**2
            assert np.max(np.abs(prob.sum(axis=1)-1)) < 2.e-10
            C2 = .5+prob@D/(L*w)
            print("  t=6..12 range, Fmax, S(12)/W",
                  f"{np.ptp(C2):.5f} {prob[:,k].max():.6f} {entropy(late[-1])/w:.5f}")
            del late, prob
        del states, p


if __name__ == "__main__":
    for w in (4, 6):
        probe(w)
    probe(4, 3)
