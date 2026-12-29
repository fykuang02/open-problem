"""First seam layer of PC-4354 H13, recomputed in the row basis.

For the variational construction see Jiewen Wang, Physics Commons #7031.
BASE.md gives the contractions, signs and binary64 arithmetic bounds.
"""
import numpy as np


def _fock(m):
    # Fastest digit is the last site. Each digit encodes n_up + 2*n_down.
    n = 4**m
    digits = np.array(np.unravel_index(np.arange(n), (4,)*m)).T
    pop = (digits & 1) + (digits >> 1)
    sign = 1. - 2.*(pop.sum(axis=1) % 2)
    annihilate = np.zeros((m, 2, n, n), dtype=np.float64)
    for i in range(m):
        for spin in range(2):
            cols = np.flatnonzero(digits[:,i] & (1 << spin))
            rows = cols - (1 << spin)*4**(m-i-1)
            before = pop[cols,:i].sum(axis=1) + spin*(digits[cols,i] & 1)
            annihilate[i,spin,rows,cols] = 1. - 2.*(before % 2)
    return annihilate, sign, digits


_C, _P, _digits = _fock(4)
_c, _p, _ = _fock(2)
_H = np.diag(8.*(_digits == 3).sum(axis=1))
for _i, _j in ((0,1), (2,3), (0,2), (1,3)):
    for _s in range(2):
        _r, _q = np.nonzero(_C[_i,_s])
        _H[_q,:] -= _C[_i,_s,_r,_q,None] * _C[_j,_s,_r,:]
        _H[:,_q] -= (_C[_i,_s,_r,_q,None] * _C[_j,_s,_r,:]).T


def _real(M, shape):
    a = np.asarray(M)
    if a.shape != shape or a.dtype != np.float64 or not np.isfinite(a).all():
        raise ValueError('requires finite binary64 matrices of the indicated shape')
    return a


def _inside(D):
    # Columns (x0,y0), (x1,y1) -> rows (x0,x1), (y0,y1).
    swap = _digits[:,[0,2,1,3]]
    ix = np.ravel_multi_index(swap.T,(4,)*4)
    odd = (swap == 1) | (swap == 2)
    signs = 1. - 2.*(odd[:,1] & odd[:,2])
    return (D[np.ix_(ix,ix)] * signs[:,None]) * signs[None,:]


def _pair_axes(M):
    # (a,b;a',b') -> (a,a';b,b') as an array of scalar coefficients.
    return np.ascontiguousarray(
        M.reshape(16,16,16,16).transpose(0,2,1,3)
    ).reshape(256,256)


def _dot(a,b):
    return float(np.sum(np.sum(a*b, axis=1)))


def _join(a,b):
    return (a[:,None,:,None]*b[None,:,None,:]).reshape(256,256)


def _one(g, top, bottom):
    # E,A and B,F, where E,F are the inward rows and the gate acts on A,B.
    ta = _pair_axes(_inside(top))
    bf = _pair_axes(_inside(bottom))
    unit = np.eye(16).ravel()
    ra = (ta.T @ unit).reshape(16,16)
    rb = (bf @ unit).reshape(16,16)
    cost = _dot((g.T @ _H) @ g, _join(ra,rb))
    for i in range(2):
        for s in range(2):
            ext = (_c[i,s].T * _p[None,:]).ravel()
            inserted_a = (ta.T @ ext).reshape(16,16)
            left = (g.T @ _C[i,s]) @ g
            cost -= 2.*_dot(left, _join(inserted_a,rb))
            inserted_b = (bf @ _c[i,s].ravel()).reshape(16,16)
            right = (g.T @ (_C[2+i,s].T * _P[None,:])) @ g
            cost -= 2.*_dot(right, _join(ra,inserted_b))
    return cost


def _link(g, h, top, bottom):
    # Input axes A,C (top) and B,D (bottom), gate axes A,B and C,D.
    # Since b+b'+c+c' is odd, (-1)^(bc+b'c') splits as (-1)^(bb'+cc').
    ac, bd = _pair_axes(top), _pair_axes(bottom)
    odd = _p < 0
    phase = (1. - 2.*(odd[:,None] & odd[None,:])).ravel()
    cost = 0.
    for i in (1,3):
        for s in range(2):
            left = (g.T @ (_C[i,s].T * _P[None,:])) @ g
            right = (h.T @ _C[i-1,s]) @ h
            l = _pair_axes(left) * phase[None,:]
            r = _pair_axes(right) * phase[:,None]
            cost -= 2.*_dot(l, (ac @ r) @ bd.T)
    return cost


def energy(U, edge):
    """F(U) for two plaquettes, with shift zero and lower inputs already flipped.

    U[q] is in row order (T0,T1,B0,B1). The scalar returned is per 16-site
    cell, before division by 16. The caller supplies symmetric, even RDMs
    and even gates as specified in BASE.md.
    """
    g = _real(U, (2,256,256))
    ans = 0.
    for q in range(2):
        up, low, ac, bd = (_real(edge[key+str(2*q)], (256,256))
                           for key in ('up','low','topE','botE'))
        ans += _one(g[q], up, low)
        ans += _link(g[q], g[1-q], ac, bd)
    if not np.isfinite(ans):
        raise ArithmeticError('nonfinite seam energy')
    return ans
