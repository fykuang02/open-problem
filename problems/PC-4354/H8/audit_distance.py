"""Independent integer check of the separated spin-spin-charge data.

Usage: python -IBO audit_distance.py PATH_TO_NEURALHUBBARD
The input root must contain weights/tp0_L{16,32}_*_spins.npz.
Reads only the eight pinned occupancy files. Needs NumPy.
"""
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from pathlib import Path
import sys
import numpy as np


# SHA-256, lower endpoints for D and D_rot at scale 10^15,
# and worst common-weight D-D_rot at scale 10^9 (if quoted).
CASES = {
    'L32_nngpeps': ('e31acc6b18d51cc64df53693f75644b5174be058bd68a25edac7474e3ffc2d41',
                    457503330885, -85568874, 386129),
    'L32_nnfpeps': ('581a611506649208067ba831cb4d5fa7d5ac7df85d374fd2a9ef3603fef8019c',
                    629696446831, -170405717, 544659),
    'L16_nngpeps': ('33378480512aeb99b25ba07c741527da1a9b94aa6b0aa8c003d0696021515256',
                    344643572283, 929795561, 208386),
    'L16_nngpeps_nv3': ('9c23a23050e36416e3fbcc6dbbfb01be11e23be6eee9ceb7c02250851cfde5de',
                        372269483538, 840341488, 229522),
    'L16_nnfpeps': ('61cd4a56f52b1ac98efb7eab8143124c4eef02dd58b94e5a8998c0f75218b183',
                    525212816469, 2160942970, 356682),
    'L16_pfaffian': ('c9a38df488695c2afcf3f1691494fa9c4f69fd68d78046214d491fd7a65ee3e7',
                     36198734832, 25430397307, None),
    'L16_bcs': ('0e136981df0607074dd596efe1d53974eac00437cf1da8c963cdcbb47a9e413c',
                20773734905, 19430693990, None),
    'L32_bcs': ('c8679772bee9b2a3479114584bb4ad90ea13c2a72bc6bfd8544ae68e71829b6d',
                -119311843, 468961721, None)
}
R = 2**32
Q = 2**100


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def lower_cos(j):
    """Find floor(Q cos(j pi/8)) by signed polynomial comparisons."""
    def ok(x):
        v = 4*x*x-2*Q**2
        if j == 1:
            return v <= 0 or v*v <= 2*Q**4
        if j == 2:
            return v <= 0
        if j == 3:
            return v <= 0 and v*v >= 2*Q**4
        raise ValueError(j)
    lo, hi = 0, Q
    while hi-lo > 1:
        mid = (lo+hi)//2
        if ok(mid):
            lo = mid
        else:
            hi = mid
    return lo


COS = [lower_cos(j) for j in (1, 2, 3)]


def interval(n):
    """Decode a balanced base-R integer representing a polynomial through degree 21."""
    coeff = [0]*8
    for i in range(22):
        n, a = divmod(n+R//2, R)
        coeff[i % 8] += (a-R//2)*(-1)**(i//8)
    check(n == 0, 'degree')
    lo = hi = Q*coeff[0]
    for k, c in enumerate(COS, 1):
        a = coeff[k]-coeff[8-k]
        lo += a*c+min(0,a)
        hi += a*c+max(0,a)
    return lo, hi


def rows(f, slope):
    """Compute one polynomial per row and evaluate it at the integer R."""
    L = f.shape[-1]
    m = np.zeros((8, L), dtype=np.int64)
    for x in range(L):
        exponent = (slope*x) % 16
        m[exponent % 8, x] = 1 if exponent < 8 else -1
    # Absolute partial sums below 9L. Switch to Python integers for polynomial work.
    a = (m @ f).transpose(2, 0, 1)
    return a.astype(object) @ np.array([R**i for i in range(8)], dtype=object)


def direction(spin, charge, expected):
    """Group triples by unordered spin pair, testing all three distances directly."""
    n, L, _ = spin.shape
    z = rows(spin, 7)
    z[1::2] *= -1
    c = rows(charge, 2)  # conjugate of the 2K harmonic
    def far(i, j):
        return min(abs(i-j), L-abs(i-j)) >= L//4
    count = [0]*L
    packed = np.zeros(n, dtype=object)
    for i, j in combinations(range(L), 2):
        if far(i, j):
            valid = [k for k in range(L) if far(k, i) and far(k, j)]
            for k in valid:
                count[k] += 1
            packed += z[i]*z[j]*sum(c[k] for k in valid)
    check(count == [{16: 15, 32: 45}[L]]*L, 'triple count')
    # Every single-record polynomial has coefficient 1-norm at most
    # (L spin)*(L spin)*(9L charge)*(number of retained triples).
    check(9*L**3*sum(count) < R//2, 'balanced encoding')
    check(all(type(x) is int for x in packed), 'integer type')
    lower, upper = zip(*(interval(x) for x in packed))
    # Each spin carries 1/(2L), each density 1/(8L) and trig has scale Q.
    den = Q*32*L**3*sum(count)
    check(expected*den*n < 10**15*sum(lower), 'mean lower')
    check(10**15*sum(upper) < (expected+1)*den*n, 'mean upper')
    return lower, upper, den


def run(root):
    for state, (digest, dx, dy, bound) in CASES.items():
        blob = (root/'weights'/f'tp0_{state}_spins.npz').read_bytes()
        check(sha256(blob).hexdigest() == digest, state)
        L = int(state[1:3])
        with np.load(BytesIO(blob), allow_pickle=False) as f:
            b = np.unpackbits(f['bits'], axis=-1, bitorder='big')
        occ = b.reshape(8192, 2, L, L).astype(np.int16)
        check((occ.sum((2, 3)) == 7*L*L//16).all(), 'sector')
        s = occ[:, 0]-occ[:, 1]
        c = 8*(occ[:, 0]+occ[:, 1])-7
        x, X, den = direction(s, c, dx)
        y, Y, den2 = direction(s.transpose(0, 2, 1), c.transpose(0, 2, 1), dy)
        check(den == den2, 'denominator')
        if bound is not None:
            def test(v):
                return min(361*v, 961*v)
            lower = sum(test((a-b)*10**9-bound*den) for a,b in zip(x,Y))
            upper = sum(test((a-b)*10**9-(bound+1)*den) for a,b in zip(X,y))
            check(lower > 0 > upper, 'worst common-weight mean')
        print(state, dx, dy, bound, flush=True)
    print('PASS: all D and D_rot brackets (scale 10^15) and five worst contrasts (10^9).')


if __name__ == '__main__':
    run(Path(sys.argv[1]))
