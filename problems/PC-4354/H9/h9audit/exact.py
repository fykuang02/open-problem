"""Independent exact projected energies of the 12 frozen H9 trial states.

Python standard library, no import from the optimizer, its checker or NumPy.
All polynomial and inverse operations below are on integers.
"""
from ast import literal_eval
from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path
from struct import unpack
from sys import argv
from time import perf_counter
from zipfile import ZipFile

SRC = Path(__file__).resolve().parent.parent / "h9gaussian" / "cert"
V, N, M, B = 256, 32, 112, 8
MULT = [1, 2, 2, 2, 1]
STARTS = ["stripe", "both", "d"]


def check(cond, detail):
    if not cond:
        raise ArithmeticError(detail)


def divide(a, b):
    q, r = divmod(a, b)
    check(not r, "nonintegral division")
    return q


def read(path):
    with ZipFile(path) as archive:
        check(archive.namelist() == ["q.npy"], "entry")
        raw = archive.read("q.npy")
    check(raw[:8] == b"\x93NUMPY\x01\x00", "npy")
    start = 10 + int.from_bytes(raw[8:10], "little")
    head = literal_eval(raw[10:start].decode("ascii"))
    check(head == dict(descr="<i8", fortran_order=False, shape=(B, 2*N, N)), "layout")
    digits = unpack(f"<{B*2*N*N}q", raw[start:])
    iterator = iter(digits)
    blocks = [[[next(iterator) for _ in range(N)] for _ in range(2*N)] for _ in range(B)]
    for j in (1, 3, 5):
        check(blocks[j] == blocks[j+1], "unequal standing waves")
    print("input", path.name, sha256(raw).hexdigest(), flush=True)
    return [blocks[k] for k in (0, 1, 3, 5, 7)]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def product(a, b):
    bt = list(zip(*b))
    return [[dot(row, col) for col in bt] for row in a]


def gram(w):
    return product(zip(*w), w)


def adjugate(matrix):
    """Symmetric Bareiss elimination followed by triangular back substitution."""
    n = len(matrix)
    u = [row[:] for row in matrix]
    prev = 1
    for k in range(n):
        row = u[k]
        pivot = row[k]
        check(pivot > 0, "positive leading minors")
        for i in range(k+1, n):
            v = u[i]
            b = row[i]
            for j in range(i, n):
                v[j] = divide(pivot*v[j] - b*row[j], prev)
        prev = pivot
    det = prev
    adj = [[0]*n for _ in range(n)]
    for k in reversed(range(n)):
        rhs = det*(u[k-1][k-1] if k else 1)
        tail = u[k][k+1:]
        for j in reversed(range(k, n)):
            val = (rhs if j == k else 0) - dot(tail, adj[j][k+1:])
            adj[k][j] = adj[j][k] = divide(val, u[k][k])
    return det, adj


def test_adjugate(a,b):
    for z in (1,17):
        mat = [[z*u+v for u, v in zip(r,s)] for r,s in zip(a,b)]
        d, inv = adjugate(mat)
        ref = [[d*(i==j) for j in range(N)] for i in range(N)]
        check(product(mat,inv) == ref, "adjugate test")


def terms(w, a):
    """Packed independent entries of W a W^T, with a symmetric."""
    rows = product(w, a)
    x, y = 0, 0
    out = []
    for offset in (0, N):
        r = rows[offset:offset+N]
        t = w[offset:offset+N]
        for i in range(N):
            j = (i//16)*16 + ((i+1)%16)
            x -= 2*dot(r[i], t[j])
            if i < 16:
                y -= 2*dot(r[i], t[i+16])
        out.extend((x, y))
        x, y = 0, 0
    out.extend(dot(rows[i], w[i]) for i in range(N))
    out.extend(dot(rows[i+N], w[i+N]) for i in range(N))
    out.extend(dot(rows[i], w[i+N]) for i in range(N))
    return out


def node(w, a, b, z):
    mat = [[z*u+v for u, v in zip(r, s)] for r, s in zip(a, b)]
    det, adj = adjugate(mat)
    return det, terms(w, adj)


def prepared(w):
    return w, gram(w[:N]), gram(w[N:])


def gram_test(w):
    a, b = gram(w[:N]), gram(w[N:])
    scale = 1 << 106
    defect = max(abs(a[i][i]+b[i][i]-scale) +
                 sum(abs(a[i][j])+abs(b[i][j]) for j in range(N) if j != i)
                 for i in range(N))
    check(defect <= scale >> 45, "Gram defect")
    return [i for i in range(N) if a[i][i] > b[i][i]], a, b


def select(x, cols):
    return [[row[j] for j in cols] for row in x]


def pad(x):
    return [[0]*len(x[0]) for _ in x]


def cross(a, b, adja, adjb, det):
    """g times diag((I-P_a)b), with b factorized as (u v^+) and g=deta detb."""
    u, v = b
    w = product(u, adjb)
    t = product(a, adja)
    correction = product(t, product(zip(*a), w))
    return [det*dot(x, y)-dot(c, y) for x, c, y in zip(w, correction, v)]


def corrected(w, j):
    """Two augmented integer matrices for the exact projected C60 orbitals."""
    k = [i for i in range(N) if i not in j]
    a, b = w[:N], w[N:]
    aj, ak, bj, bk = select(a,j), select(a,k), select(b,j), select(b,k)
    da, aa = adjugate(gram(aj))
    db, ab = adjugate(gram(bk))
    pa = terms(aj + pad(aj), aa)
    pb = terms(pad(bk) + bk, ab)
    g = da*db
    x = cross(aj, (ak,bk), aa, ab, da)
    y = cross(bk, (bj,aj), ab, aa, db)
    left = prepared([[q if i in j else 0 for i, q in enumerate(r)] for r in a]+b)
    right = prepared(a+[[q if i in k else 0 for i, q in enumerate(r)] for r in b])
    def compute(z):
        lj, fj = node(*left, z)
        lk, fk = node(*right, z)
        den = z**len(j)
        h = divide(lj*lk, den)
        num = [divide(g*z*(lk*u+lj*v) - lj*lk*(db*s+da*z*t), z*den)
               for u,v,s,t in zip(fj,fk,pa,pb)]
        return g*h, num
    return compute, (g, x, y)


def poly(values):
    """Unique polynomial through values at 1,...,len(values)."""
    d = values[:]
    p = [0]*len(d)
    fac = 1
    basis = [1]
    for n in range(len(values)):
        coeff = divide(d[0], fac)
        for i, u in enumerate(basis):
            p[i] += u*coeff
        d = [y-x for x,y in zip(d,d[1:])]
        fac *= n+1
        basis = [x-(n+1)*y for x,y in zip([0]+basis, basis+[0])]
    return p


def extend(vals, last):
    """Extend a scalar list by finite differences. Final two differences must be zero."""
    out, d, tail = list(vals), list(vals), []
    while d:
        tail.append(d[-1])
        d = [y-x for x,y in zip(d,d[1:])]
    check(tail[-1] == tail[-2] == 0, "cofactor degree")
    while len(out) < last:
        for j in range(len(tail)-2,-1,-1):
            tail[j] += tail[j+1]
        out.append(tail[0])
    return out


def bilinear(r, s):
    return (dot(r[:N], s[N:2*N]) + dot(r[N:2*N], s[:N])
            - 2*dot(r[2*N:], s[2*N:]))


@dataclass
class Mode:
    norm: list
    tx: list
    ty: list
    own: list
    cof: list
    correction: tuple | None
    count: int


def mode(w, pure, fix):
    j, a, b = gram_test(w)
    test_adjugate(a,b)
    if pure:
        check(all(a[i][i]*b[i][i] == 0 for i in range(N)), "pure")
    corr = None
    if fix:
        check(all(5*max(a[i][i],b[i][i]) >= 3*(1 << 106) for i in range(N)), "selection")
        f, corr = corrected(w, j)
    elif pure:
        z0, y0 = node(w,a,b,1)
        check(not any(y0[-N:]), "pure sectors")
        def f(t):
            factor = t**len(j)
            r = y0[:]
            for i in range(len(r)):
                r[i] = divide(factor*r[i], t if i < 2 or 4 <= i < 4+N else 1)
            return factor*z0, r
        check(f(37) == node(w,a,b,37), "stripe scaling")
    else:
        def f(t):
            return node(w,a,b,t)
    val, kx, ky, own, coef = [], [], [], [], []
    for z in range(1,N+3):
        h, vec = f(z)
        local = vec[4:]
        val.append(h)
        kx.append(z*vec[0]-vec[2])
        ky.append(z*vec[1]-vec[3])
        own.append(divide(bilinear(local,local),2*h))
        coef.append(local)
    norm, tx, ty, self_pair = map(poly,(val,kx,ky,own))
    check(norm[-1] == tx[-1] == ty[-1] == 0 and not any(self_pair[N-1:]), "degrees")
    check(min(norm) >= 0 and sum(norm) > 0, "norm polynomial")
    rows = list(zip(*(extend(column,2*N-1) for column in zip(*coef))))
    return Mode(norm[:-1], tx[:-1], ty[:-1], self_pair[:N-1], rows, corr, len(j))


def convolution(p, q):
    r = [0]*min(M+1, len(p)+len(q)-1)
    for i, a in enumerate(p):
        if a:
            for j,b in enumerate(q[:M+1-i]):
                if b:
                    r[i+j] += a*b
    return r


def folded(modes):
    """Extract the one needed coefficient, with no approximation in the Gram matrices."""
    from functools import cache
    inds = tuple(k for k,r in enumerate(MULT) for _ in range(r))
    @cache
    def factors(kept):
        if len(kept) == 1:
            return modes[kept[0]].norm
        s = len(kept)//2
        return convolution(factors(kept[:s]),factors(kept[s:]))
    def coeff(p, power, exclude):
        kept = list(inds)
        for k in exclude:
            kept.remove(k)
        q = factors(tuple(kept))
        return sum(a*q[power-r] for r,a in enumerate(p)
                   if a and 0 <= power-r < len(q))
    z = factors(inds)[M]
    check(z > 0, "projection")
    kine = [0]
    onsite = 0
    for i,u in enumerate(modes):
        n = MULT[i]
        kine[0] += n * coeff(u.tx,M,[i])
        kine.append(n * coeff(u.ty,M,[i]))
        onsite += n*n * coeff(u.own,M-1,[i])
        for j,v in enumerate(modes[:i]):
            vals = [bilinear(r,s) for r,s in zip(u.cof,v.cof)]
            onsite += n*MULT[j]*coeff(poly(vals),M-1,[i,j])
    factors.cache_clear()
    return z, kine, onsite


def phase(modes, z):
    scale = prod(u.correction[0]**r for u,r in zip(modes,MULT))
    x, y = [0]*N, [0]*N
    for u,r in zip(modes,MULT):
        g, tx, ty = u.correction
        w = r*divide(scale,g)
        for j in range(N):
            x[j] += w*tx[j]
            y[j] += w*ty[j]
    p = F(scale**3,z)
    slope = F(-16*scale*dot(x,y), N*B*B*z)
    return p, slope


def radicals():
    d = 1 << 192
    a = isqrt(2*d*d)
    c = isqrt(d*(2*d+a))
    e = isqrt(d*(2*d-a-1))
    # Upper endpoints rounded towards the exterior.
    return [(2*d,2*d), (c,1+isqrt(d*(2*d+a+1))), (a,a+1),
            (e,1+isqrt(d*(2*d-a))), (0,0)], d


def energy(z, kinetic, onsite):
    intervals, d = radicals()
    lo = hi = (kinetic[0] + 8*M*z - divide(8*onsite,B))*d
    for k,(a,b) in zip(kinetic[1:], intervals):
        lo += min(k*a,k*b)
        hi += max(k*a,k*b)
    return F(lo,d*V*z), F(hi,d*V*z)


def digits(value, places=24):
    n = value*10**places
    q = (n.numerator*2+n.denominator)//(n.denominator*2)
    left,right = divmod(abs(q),10**places)
    return ("-" if q < 0 else "")+f"{left}.{right:0{places}d}"


def trial(name):
    t = perf_counter()
    pure, fix = name.startswith("stripe"), name == "both60"
    modes = []
    for i,w in enumerate(read(SRC/f"{name}.npz")):
        modes.append(mode(w,pure,fix))
        print("mode", i, "seconds", int(perf_counter()-t), flush=True)
    if pure or fix:
        check(sum(u.count*r for u,r in zip(modes,MULT))==M, "selected count")
    z, kine, onsite = folded(modes)
    lo,hi = energy(z,kine,onsite)
    check(lo <= hi and hi-lo < F(1,10**50), "interval")
    print(name, "e", digits(lo), "seconds", int(perf_counter()-t),flush=True)
    if fix:
        p, slope = phase(modes,z)
        print("p", digits(p), "slope", digits(slope),flush=True)
    else:
        p, slope = None, None
    return lo, hi, p, slope


def box(label, lo, hi, places=24):
    scale = 10**places
    q = (scale*lo).__floor__()
    check(F(q,scale) <= lo <= hi < F(q+1,scale), "box")
    print(label, f"in [{q},{q+1}) * 10^-{places}", flush=True)


def verify():
    for it in (12,15,16,60):
        cases = {}
        for tag in STARTS:
            code = tag+str(it)
            results = trial(code)
            box(code, *results[:2])
            cases[tag] = results
        sl, su, _, _ = cases["stripe"]
        cl, cu, p, slope = cases["both"]
        dl, du, _, _ = cases["d"]
        diff = cl-su, cu-sl
        check((diff[0] if it < 16 else -diff[1]) > F(58,10**6),"stripe and coexistence")
        check(dl-max(su,cu) > F(49,100),"paired separation")
        box(f"gap{it}", *diff)
        if it == 60:
            check(F(97,100) < p < 1 and slope > 0, "leading state")
            check(diff[0]+slope > F(527,10**6), "dephasing")
            left, right = -diff[1]/slope, -diff[0]/slope
            check(F(504,1000) < left <= right < F(506,1000), "crossing")
            box("probability",p,p)
            box("slope",slope,slope)
            box("at x=1",diff[0]+slope,diff[1]+slope)
            box("crossing",left,right)
    print("All independent full-Gram checks passed.", flush=True)


if __name__ == "__main__":
    if len(argv) > 1:
        for name in argv[1:]:
            check(name in {t+str(i) for t in STARTS for i in (12,15,16,60)}, "input name")
            trial(name)
    else:
        verify()
