"""Offline, independent H8 all-grid audit of the 32x32 NN-GPEPS endpoint file.

Usage: python -IBO grid_direct.py PATH_TO_NEURALHUBBARD
Only the pinned data file is read. Requires Python 3.11+ and NumPy.
"""
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
from math import factorial
from pathlib import Path
import sys

import numpy as np

HASH = 'e31acc6b18d51cc64df53693f75644b5174be058bd68a25edac7474e3ffc2d41'
N, L, V = 8192, 32, 1024
S = 2**20       # scale of the direct phase table
J = 2**24       # outward power quantization before weighting
A, B = 361, 961


def check(ok, description):
    if not ok:
        raise ValueError(description)


def roots():
    # Machin's identity. Truncation after 14 terms incurs at most the
    # next term by alternation. Use |cos'| <= 1 for argument uncertainty.
    def atan(d):
        return sum(F((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(14))
    pi0 = 16*atan(5)-4*atan(239)
    eps = F(16, 29*5**29)+F(4, 29*239**29)
    octant = []
    for k in range(9):
        x = pi0*k/16
        u = sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(11))
        err = eps*k/16+x**22/factorial(22)     # Taylor through degree 21
        z = (u*S+F(1,2))//1
        check(abs(u*S-z)+err*S < F(1,2), 'cosine rounding')
        octant.append(z)
    def cos(k):
        j = min(k%32, (-k)%32)
        return octant[j] if j <= 8 else -octant[16-j]
    c = np.array([cos(k) for k in range(32)], dtype=np.int32)
    check(int(np.abs(c).max()) == S, 'phase table range')
    return c


def fields(root):
    raw = (root/'weights/tp0_L32_nngpeps_spins.npz').read_bytes()
    check(sha256(raw).hexdigest() == HASH, 'archive SHA-256')
    with np.load(BytesIO(raw), allow_pickle=False) as a:
        b = a['bits']
        check(tuple(a['shape']) == (N, 2*V), 'declared shape')
    check(b.dtype == np.uint8 and b.shape == (N, 2*V//8), 'packed array')
    bits = (b[...,None] >> np.arange(7,-1,-1,dtype=np.uint8)) & 1
    u, d = bits.astype(np.int32).reshape(N,2,V).transpose(1,0,2)
    check(np.all(u.sum(1)==448) and np.all(d.sum(1)==448), 'particle counts')
    # n-1 and n-7/8 agree in all nonzero Fourier modes. DC is set separately.
    return np.ascontiguousarray(u+d-1), np.ascontiguousarray(u-d)


def min_floor(values):
    """Floor of the least normalized weighted mean for each row."""
    # For a minimizing mean r, minimizing sum_i h_i (v_i-r) gives zero.
    # Thus an optimum uses B on a sorted prefix and A elsewhere.
    # Include the empty prefix. All integer quotients round towards -infinity.
    ordered = np.sort(values, axis=1)
    prefix = np.cumsum(ordered, axis=1, dtype=np.int64)
    common = A*prefix[:, -1:]
    numerators = common+(B-A)*prefix
    weights = A*N+(B-A)*np.arange(1,N+1,dtype=np.int64)
    return np.minimum(common[:,0]//(A*N), (numerators//weights).min(axis=1))


def run(c, f, label, target, factor, expected, expected_interval):
    # Every partial dot product fits signed 32 bits. Per-record power
    # differences fit signed 64 bits, and so do prefix-weighted totals
    # following division by J. No floating point enters any test.
    check(np.all(abs(f).sum(1) <= V) and V*S < 2**31, 'direct dot bound')
    limit = 2*(V*S+V//2)**2
    check(limit+J < 2**63 and B*N*((limit+J-1)//J) < 2**63, 'power bound')
    check(S*S % J == 0, 'power units')
    units = V*factor*(S*S//J)
    x,y = np.divmod(np.arange(V,dtype=np.int32), L)
    e = (np.abs(f).sum(1)+1)//2  # component error at scale S
    def intensity(modes):
        p,r = np.divmod(np.asarray(modes,dtype=np.int32), L)
        k = (p[:,None]*x + r[:,None]*y) % L
        # One direct 2-D phase per site, without intermediate rounding.
        re = np.abs(f @ c[k].T).astype(np.int64).T
        im = np.abs(f @ c[(8-k)%L].T).astype(np.int64).T
        low = np.maximum(re-e,0)**2 + np.maximum(im-e,0)**2
        high = (re+e)**2 + (im+e)**2
        if 0 in modes:
            low[modes.index(0)] = high[modes.index(0)] = 0
        return low, high

    i,j = target
    peak = i*L+j
    partner = ((-i)%L)*L+(-j)%L
    pl,ph = intensity([peak])
    idx = [t for t in range(V) if t!=peak and t!=partner]
    check(len(idx)==1022 and idx[0]==0, 'competitor set')
    endpoints, conservative = [], []
    for start in range(0,len(idx),64):
        lo,hi = intensity(idx[start:start+64])
        # Outward integer bounds on each target-minus-competitor intensity.
        lower = (pl-hi)//J
        upper = -((lo-ph)//J)
        conservative.extend(np.minimum(A*lower,B*lower).sum(1).tolist())
        endpoints.extend(zip(min_floor(lower).tolist(),min_floor(upper).tolist()))
    check(len(endpoints)==1022, 'competitors evaluated')
    minimum = min(conservative)
    den = units*B*N
    check(minimum>0 and F(minimum,den)>expected, 'conservative claim')
    l, a = min((p,k) for (p,_),k in zip(endpoints,idx))
    h, b = min((q+1,k) for (_,q),k in zip(endpoints,idx))
    check(h > l and F(l,units)>expected, 'normalized gap')
    check((l,h,units) == expected_interval, 'normalized gap endpoints')
    print(label, 'target', target, 'competitors', len(idx))
    print('  conservative lower bound', minimum, '/', den)
    print('  normalized worst gap in [', l, '/', units, ',', h, '/', units, ')')
    print('  lower and upper endpoint indices', divmod(a,L), divmod(b,L))
    return l,h,units


def main(root):
    c = roots()
    n,z = fields(root)
    run(c,n,'charge',(4,0),1,F(83030019429960828,540994905237880832),
        (21877624,21878993,67108864))
    run(c,z,'longitudinal spin',(14,16),4,F(14439331112405460180,2163979620951523328),
        (4426500748,4426540465,268435456))
    print('Both conservative fractions and sharper normalized bounds certified.')


if __name__ == '__main__':
    main(Path(sys.argv[1]))
