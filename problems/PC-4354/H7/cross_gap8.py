"""Independent U=8 cross-check. Python 3.10+, standard library.

The PSD factors are interpreted as lists of pairs of ordinary polynomials,
without forming Chebyshev moment matrices. The plaquette calculation uses
site-major Fock order, spin interleaved, and exact rational Schur complements.
Supply a gap8.json path as the first argument, or run alongside verify_gap8.py.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb
from pathlib import Path
import json
import sys


def require(conditional, label):
    if not conditional:
        raise ValueError(label)


def site_hop(state, i, j):
    """Signed c_i^dagger c_j applied by two separate Jordan-Wigner steps."""
    if state >> i & 1 or not state >> j & 1:
        return None
    first = (state & ((1 << j) - 1)).bit_count()
    state ^= 1 << j
    second = (state & ((1 << i) - 1)).bit_count()
    return state | (1 << i), (-1)**(first + second)


def directed(state, x, y):
    for site, spin in product((x, y), (0, 1)):
        i, j = 2*site + spin, 2*(x+y-site) + spin
        hop = site_hop(state, i, j)
        if hop:
            out, sign = hop
            f = ((state >> (i ^ 1)) & 1) + ((state >> (j ^ 1)) & 1)
            yield out, sign, f


def cluster(cuts):
    blocks = pivots = 0
    for up, down in product(range(5), repeat=2):
        basis = [s for s in range(256)
                 if (s & 85).bit_count() == up and (s & 170).bit_count() == down]
        n = len(basis)
        lookup = {v: j for j, v in enumerate(basis)}
        for a0, ar, ad, at, aa, ab, aj in cuts:
            mat = [[0]*n for _ in basis]
            for j, s in enumerate(basis):
                # Sixteen times the support polynomial, unscaled.
                doublons = (s & (s >> 1) & 85).bit_count()
                mat[j][j] += 16*a0 + 2*(ar+aj)*(up+down) + 4*ad*doublons
                for x in range(4):
                    y = (x+1) % 4
                    for v, f, t in directed(s, x, y):
                        mat[lookup[v]][j] -= 4*f*(at + aa*(t == 0) + ab*(t == 2))
                        for w, g, _ in directed(v, x, y):
                            mat[lookup[w]][j] -= aj * f * g
            require(mat == list(map(list, zip(*mat))), "symmetry")
            # Eliminate from the opposite end using rational pivots.
            while mat:
                row = mat.pop()
                p = row.pop()
                require(p > 0, ("nonpositive", up, down, a0, p))
                for i, vals in enumerate(mat):
                    vals.pop()
                    if row[i]:
                        ratio = Q(row[i], p)
                        for k, z in enumerate(row):
                            if z:
                                vals[k] -= ratio*z
                pivots += 1
            blocks += 1
    print("site-major blocks, rational pivots", blocks, pivots)


# Polynomial coefficients are in ascending order in x = epsilon / 4.
def basis_polynomials():
    T = [[1], [0, 1]]
    for _ in range(5):
        new = [0] + [2*a for a in T[-1]]
        for i, a in enumerate(T[-2]):
            new[i] -= a
        T.append(new)
    return T


T = basis_polynomials()


def polynomial(coeff):
    out = [0]*7
    for z, t in zip(coeff, T, strict=True):
        for i, v in enumerate(t):
            out[i] += z*v
    return out


def pairs(rows):
    # Sum the squared trial fields c(x), B(x) row by row.
    require(len(rows) == 14, "factor row count")
    cc, cb, bb = ([0]*13 for _ in range(3))
    for row in rows:
        require(len(row) == 14 and all(type(z) is int for z in row), "factor")
        p, q = polynomial(row[:7]), polynomial(row[7:])
        for i, j in product(range(7), repeat=2):
            cc[i+j] += p[i]*p[j]
            cb[i+j] += 2*p[i]*q[j]
            bb[i+j] += q[i]*q[j]
    return cc, cb, bb


def walks():
    # Integrate x^j against the bare Brillouin-zone measure.
    paths = {(0, 0): 1}
    result = []
    for j in range(14):
        result.append(Q(paths.get((0, 0), 0), (-4)**j))
        new = {}
        for (x, y), count in paths.items():
            for u, v in ((x+1,y), (x-1,y), (x,y+1), (x,y-1)):
                new[u,v] = new.get((u,v), 0) + count
        paths = new
    return result


bare = walks()
r = Q(7,16)


def functional(cuts, factors, lo, hi):
    require(len(factors) == 22, "factor count")
    # Coefficients of x^j integrated against n, ell, z or w.
    n, ell, z, w = ([Q(0)]*14 for _ in range(4))
    offset = bond = Q(0)
    for index, rows in enumerate(factors[:6]):
        cc, cb, bb = pairs(rows)
        # The plus masses are (1,r,r) times the bare measure minus the minus masses.
        plus = index in (2,3,5)
        if index < 4:
            sign = 1 if index % 2 == 1 else -1
            pols = []
            for poly in (cc, cb, bb):
                pols.append([(poly[i] if i < 13 else 0)
                             + (sign*poly[i-1] if i else 0) for i in range(14)])
        else:
            gap = Q(457 if hi <= 4 else 499, 100)
            cost = lo if plus else gap-hi
            sign = 1 if plus else -1
            pols = [[Q(0)]*14 for _ in range(3)]
            for i in range(13):
                # Acting on the c leg gives sign*(4x c + 8B).
                pols[0][i+1] += sign * 4*cc[i]
                pols[1][i+1] += sign * 4*cb[i]
                pols[1][i] += sign * 8*cc[i]
                pols[2][i] += sign * 8*cb[i]
                for j, poly in enumerate((cc, cb, bb)):
                    pols[j][i] -= cost*poly[i]
                w[i] += bb[i]
                if plus:
                    v = bb[i]*bare[i]
                    # w_plus = w + (8r - t + 2y + epsilon*b1) times the bare measure.
                    offset += 8*r*v
                    n[1] -= 4*v
                    ell[1] += 8*v
                    bond += 4*bb[i]*bare[i+1]
        for density, poly, mass in zip((n, ell, z), pols, (1, r, r)):
            for i, value in enumerate(poly):
                if plus:
                    offset += value*mass*bare[i]
                    density[i] -= value
                else:
                    density[i] += value

    # Scalar forms in coordinate order (constant, d, t, a, b, b1).
    h = 1-2*r
    scalar = [(0,1,0,0,0,0), (r,-1,0,0,0,0),
              (2*h,2,0,1,0,0), (2*h,2,0,-1,0,0),
              (0,2,0,0,1,0), (0,2,0,0,-1,0)]
    for a0, ar, ad, at, aa, ab, aj in cuts:
        scalar.append(tuple(Q(v, 100000) for v in (a0+ar*r, ad, at, aa, ab, aj)))
    scalar.append((Q(813065,1000000),8,2,0,0,0))
    d = Q(0)
    for form, rows in zip(scalar, factors[6:], strict=True):
        require(len(rows) == len(rows[0]) == 1 and type(rows[0][0]) is int, "scalar factor")
        k, ds, tt, aa, ab, aj = [rows[0][0]**2 * s for s in form]
        offset += k
        d += ds
        n[1] += 4*(tt+aa)
        ell[1] -= 8*aa
        z[1] += 4*(ab+aa)
        bond += aj

    # Express x^k via the binomial expansion of cos(theta)^k.
    # No Chebyshev product formula or affine matrix encoding is used.
    moments = []
    for poly in (n, ell, z, w):
        row = [Q(0)]*14
        for k, coeff in enumerate(poly):
            for j in range(k+1):
                row[abs(k-2*j)] += Q(coeff*comb(k,j), 1 << k)
        moments.append(row)
    n, ell, z, w = moments
    offset += r*n[0]
    d += ell[0]+z[0]-8*w[0]
    ell[1] -= 8*w[0]
    residual = [d, bond] + n[1:] + ell[1:] + z[1:] + w[1:]
    return offset, residual


def run(path):
    obj = json.loads(path.read_text(encoding='ascii'))
    require(obj["degree"] == 6 and obj["scale"] == 10**12, "metadata")
    cuts = obj["cuts"]
    require(len(cuts) == 9 and all(len(row) == 7 and all(type(v) is int for v in row)
                                   for row in cuts), "cuts")
    cluster(cuts)
    pos = Q(-10)
    margins = []
    for i, (a, b, c, e, rows) in enumerate(obj["boxes"], 1):
        lo, hi = Q(a,b), Q(c,e)
        require(lo == pos and lo < hi and not lo < 4 < hi, "cover")
        pos = hi
        center, coeff = functional(cuts, rows, lo, hi)
        require(len(coeff) == 54, "coordinate count")
        margin = (-center-200*sum(abs(x) for x in coeff))/10**24
        require(margin > 0, (i, lo, hi, margin))
        margins.append(margin)
        print(i, lo, hi, "margin floor x 10^12", int(margin*10**12))
    require(pos == 14 and len(margins) == 27, "intervals")
    print("minimum margin floor x 10^12", int(min(margins)*10**12))
    print("PASS independent ordinary-polynomial reconstruction")


if __name__ == "__main__":
    loc = Path(__file__).resolve()
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else loc.with_name("gap8.json")
    run(path)
