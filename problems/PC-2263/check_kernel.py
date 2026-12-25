"""Check (K1)-(K4) for integer and half-integer auxiliary spins.

Run with Python 3 and NumPy. The physical channels use complex floating
point. Jacobi reduction, eigenvalues, residues and kernel use fractions.
"""

from fractions import Fraction as F
from functools import lru_cache
from math import prod, sqrt

import numpy as np


def jacobi(n, m):
    a, b = F(m-n, 2), F(m+n, 2)
    nodes = [(a+i)**2 for i in range(1, n)]
    weights = [(a+i)*(y-a*a)*(b*b-y) for i, y in enumerate(nodes, 1)]
    total = F(n*m*(n*n-1)*(m*m-1), 12)
    assert sum(weights) == total

    # Store the diagonal and squared off-diagonals of (K3).
    h = [F(n*n+m*m-2*l*(l+1), 4) for l in range(1, n)]
    e = [F(l*(l+2)*(n*n-(l+1)**2)*(m*m-(l+1)**2),
           4*(2*l+1)*(2*l+3)) for l in range(1, n-1)]

    # The (1,1) resolvent is the trailing minor over the full determinant.
    # Its residues give the squared first components of all eigenvectors.
    for y, w in zip(nodes, weights):
        det, minor = F(1), F(0)
        for i in reversed(range(len(h))):
            off = e[i] if i < len(e) else 0
            det, minor = (y-h[i])*det-off*minor, det
        assert det == 0
        assert minor == (w/total)*prod(y-x for x in nodes if x != y)
    return nodes, weights, h, e


def first_inverse(diagonal, products):
    pivot = diagonal[-1]
    for i in reversed(range(len(products))):
        pivot = diagonal[i]-products[i]/pivot
    return 1/pivot


@lru_cache(None)
def physical(n, u):
    # Build all rank bases from highest weights J_+^l. Use normalized
    # Hilbert-Schmidt inner products, with common lowering phases.
    s = (n-1)/2
    z = np.arange(s, -s-1, -1)
    plus = np.diag(np.sqrt(s*(s+1)-z[1:]*(z[1:]+1)), 1)
    spin = [(plus+plus.T)/2, (plus-plus.T)/(2j), np.diag(z)]
    pauli = np.array([np.eye(2), [[0, 1], [1, 0]],
                      [[0, -1j], [1j, 0]], np.diag([1, -1])])
    dot = sum(np.kron(p, t) for p, t in zip(pauli[1:], spin))
    lax = ((float(u)+0.5j)*np.eye(2*n)+1j*dot)/sqrt(float(u*u)+n*n/4)
    basis = []
    for l in range(n):
        x = np.linalg.matrix_power(plus, l)
        row = [x*sqrt(n)/np.linalg.norm(x)]
        for k in range(l, -l, -1):
            x = row[-1]
            row.append((plus.T @ x - x @ plus.T)/sqrt((l+k)*(l-k+1)))
        basis.append(np.array(row))

    blocks = {}
    for l in range(1, n):
        emitted = []
        for x in basis[l]:
            y = lax.conj().T @ np.kron(np.eye(2), x) @ lax
            emitted.append(np.einsum('aij,jrik->ark', pauli,
                                     y.reshape(2, n, 2, n))/2)
        for k in range(max(l-1, 0), min(l+2, n)):
            blocks[l, k] = np.einsum('pij,qbij->qbp',
                                     basis[k].conj(), np.array(emitted))/n
    return blocks


def check(n, m, u, v, data):
    nodes, weights, h, e = data
    t, T = F(n*n-1, 4), F(m*m-1, 4)
    d, D = u*u+F(n*n, 4), v*v+F(m*m, 4)
    shift = (u-v)**2

    # Direct mixed channel. Average over the input magnetic quantum number.
    left, right = physical(n, u), physical(m, v)
    mixed = np.zeros((n-1, n), dtype=complex)
    for l, k in left:
        mixed[l-1, k] = np.vdot(left[l, k], right[l, k])/(2*l+1)

    # Independently form (K2), keeping squares for the off-diagonals.
    diag, scale, up2, down2 = [], [], [], []
    model = np.zeros_like(mixed)
    for l in range(1, n):
        c = l*(l+1)
        stay = (1-c/(2*d))*(1-c/(2*D))+u*v*c/(d*D)
        diag.append(1-stay)
        scale.append(2*d*D/c)
        al = F(l*(n*n-l*l), 4*(2*l+1))
        bl = F((l+1)*(n*n-(l+1)**2), 4*(2*l+1))
        am = F(l*(m*m-l*l), 4*(2*l+1))
        bm = F((l+1)*(m*m-(l+1)**2), 4*(2*l+1))
        down2.append((l+1)**4*al*am/(d*D)**2)
        up2.append(l**4*bl*bm/(d*D)**2)
        model[l-1, l-1:l+1] = sqrt(down2[-1]), float(stay)
        if l+1 < n:
            model[l-1, l+1] = sqrt(up2[-1])
    err = np.max(abs(model-mixed))
    assert err < 1e-11

    edge = []
    for i in range(n-2):
        # Products of opposite entries are invariant under diagonal similarity.
        a = e[i]/(scale[i]*scale[i+1])
        assert a > 0 and a*a == up2[i]*down2[i+1]
        edge.append(a)
    shifted = [x+shift for x in h]
    assert [a*b for a, b in zip(scale, diag)] == shifted

    # Divide the three kernel evaluations by sqrt(t*T) to keep them rational.
    k2 = F(4, 3)/(d*D)*first_inverse(diag, edge)
    k4 = F(4, 3)*first_inverse(shifted, e)
    k1 = sum(w/(y+shift) for w, y in zip(weights, nodes))/(n*m*t*T)
    assert k2 == k4 == k1
    direct = np.linalg.solve(np.eye(n-1)-mixed[:, 1:], mixed[:, 0])[0]
    err2 = abs(direct-float(k1)*sqrt(t*T))
    assert err2 < 1e-10
    if n == m and u == v:
        assert k1*t == 1
    return err, err2


if __name__ == '__main__':
    pairs = [(2, 2), (2, 5), (3, 4), (4, 4), (4, 7), (5, 8), (6, 6),
             (7, 9), (8, 10), (9, 9)]
    params = [(0, 0), (F(-2, 3), F(-2, 3)), (0, F(1, 3)),
              (F(-7, 2), F(4, 3)), (F(5, 2), F(1, 2))]
    errors = []
    for n, m in pairs:
        data = jacobi(n, m)
        for u, v in params:
            errors.append(check(n, m, F(u), F(v), data))
    print(f'Exact K3 spectra and weights passed for {len(pairs)} spin pairs.')
    print(f'Exact K2 to K3, K4 and K1 comparisons passed for {len(errors)} cases.')
    print('Max physical K2 entry and K1 errors: %.3g, %.3g' %
          tuple(np.max(errors, axis=0)))
