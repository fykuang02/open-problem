"""Certified canonical input for the PC-4354 H13 variational calculation.

Data and strip convention: Jiewen Wang, Physics Commons #7031, v7.
See CANONICAL.md for error bounds. Requires NumPy and binary64 arithmetic.
"""
from collections import defaultdict
from contextlib import nullcontext
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
from math import frexp, sqrt
from pathlib import Path

import numpy as np

try:
    from threadpoolctl import threadpool_limits
except ImportError:
    threadpool_limits = None


SOURCE = "c19158870409d5ad299f07f18815d3cfa496ff0a372d8b11e05555ef39e31485"
SHIFT = 14 * 128
EPS = 2.**-44
RHO_MIN = 2.**-28
RHO_ERR = 2.e-12
ETA = 2.e-12
U = 2.**-53
PAD = 1.00000001
SMALL = 2.**-300


def _check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def _norm(a):
    _check(a.size <= 200000 and a.dtype == np.float64, "norm input")
    val = sqrt(float(np.sum(a*a)))
    _check(val < 128, "norm range")
    return PAD*val + SMALL


def _split(a):
    # Quantize on a power-of-two grid scaled to the largest entry.
    m = float(np.max(np.abs(a)))
    if m == 0:
        return a, a
    _check(2.**-250 <= m <= 8, "block range")
    s = 20 - frexp(m)[1]
    hi = np.ldexp(np.rint(np.ldexp(a, s)), -s)
    return hi, a-hi


def _product(a, b):
    k = a.shape[1]
    _check(1 <= k <= 762 and k == b.shape[0], "inner dimension")
    h, l = _split(a)
    x, y = _split(b)
    leading = h @ x
    remainder = (h @ y) + (l @ b)
    value = leading + remainder
    tails = _norm(h)*_norm(y) + _norm(l)*_norm(b)
    error = 2*U*(_norm(value) + (k+2)*tails) + SMALL
    return value, PAD*error


def _tensors(z):
    levels = [defaultdict(list) for _ in range(16)]
    dimensions = [{} for _ in range(17)]
    data = z["data"]
    peak = [0, 0]
    sites = {(0, 0): 0, (1, 1): 1, (1, -1): 2, (2, 0): 3}
    for row, off, scale in zip(z["keys"].tolist(), z["ptr"].tolist(), z["scale"]):
        i, n, j, d, s, m, t, a, b = row
        _check((m, t) == (n+d, j+s) and (n+j) % 2 == 0, "charge flow")
        _check(abs(j) < 64 and abs(t) < 64 and 0 <= i < 16, "charge encoding")
        left, right = 128*n+j, 128*m+t
        _check(1 <= a <= 222 and 1 <= b <= 222, "matrix dimension")
        _check(dimensions[i].setdefault(left, a) == a and
               dimensions[i+1].setdefault(right, b) == b, "bond dimension")
        label = left, sites[d, s], right
        value = data[off:off+a*b].reshape(a, b).astype(np.float64)*scale
        levels[i][right].append((label, value))
        peak[0] = max(peak[0], a, b)
    _check(all(sum(row.values()) == 2000 for row in dimensions), "bond sum")
    _check({k+SHIFT: v for k,v in dimensions[0].items()} == dimensions[-1],
           "periodic dimensions")
    result = []
    defect = 0.
    for i, level in enumerate(levels):
        layer = {}
        _check(level.keys() == dimensions[i+1].keys(), "right sector")
        for labels in level.values():
            raw = np.vstack([a for _,a in labels])
            rows, cols = raw.shape
            _check(cols <= rows <= 762, "stack size")
            peak[1] = max(peak[1], rows)
            q, r = np.linalg.qr(raw, mode="reduced")
            q = q * np.where(np.diag(r) < 0, -1., 1.)
            gram, err = _product(q.T, q)
            bound = PAD*(_norm(gram - np.eye(cols)) + err)
            _check(bound <= EPS, "isometry defect")
            defect = max(defect, bound)
            offset = 0
            for key, old in labels:
                _check(key not in layer, "duplicate block")
                layer[key] = np.ascontiguousarray(q[offset:offset+len(old)])
                offset += len(old)
        _check({l for l,_,_ in layer} == dimensions[i].keys(), "left sector")
        result.append(layer)
    _check(peak == [222, 762] and sum(map(len, result)) == 2294, "block totals")
    return result, dimensions, defect


def _input(z, dim):
    rho = {}
    tr = Fraction(0)
    charges = [[], []]
    for k, size in dim.items():
        n, j = divmod(k+64, 128)
        j -= 64
        charges[0].append((n+j)//2)
        charges[1].append((n-j)//2)
        x = z[f"rho_{n}_{j}"]
        _check(x.shape == (size,size) and np.array_equal(x, x.T), "density")
        _check(x.dtype == np.float64 and np.max(np.abs(x)) <= 1, "input range")
        tr += sum(Fraction(float(a)) for a in np.diag(x))
        shifted = x - (2.**-27)*np.eye(size)
        L = np.linalg.cholesky(shifted)
        product, err = _product(L, L.T)
        _check(PAD*(_norm(shifted-product) + err + 2.**-40) <= 2.**-30,
               "lower eigenvalue proof")
        rho[k+SHIFT, k+SHIFT] = x
    _check([(min(c),max(c)) for c in charges] == [(-3, 4), (-4, 2)], "spin ranges")
    _check(abs(tr-1) <= Fraction(1, 2**48), "trace")
    return rho


def _back(layer, x):
    blocks = {}
    cost = 0.
    for (l, _, r), a in layer.items():
        y, e = _product(a, x[r,r])
        z, f = _product(y, a.T)
        # ||a||_2 <= sqrt(1+EPS). Allow up to three additions per left block.
        cost += sqrt(len(z))*(f + PAD*e + 8*U*_norm(z))
        if (l,l) in blocks:
            blocks[l,l] += z
        else:
            blocks[l,l] = z
    for v in blocks.values():
        v[:] = (v + v.T)*.5
        cost += sqrt(len(v))*(4*U*_norm(v) + SMALL)
    return blocks, PAD*cost + SMALL


def _prepare(z):
    _check(tuple(int(z[k]) for k in ("W","n","nc","shift","flip"))
           == (4,16,14,0,1), "metadata")
    T, dims, defect = _tensors(z)
    R = [None]*17
    R[16] = _input(z, dims[0])
    error = 2.**-48
    peak = error
    for i in range(15,-1,-1):
        R[i], rounding = _back(T[i], R[i+1])
        _check({x[0] for x in R[i]} == dims[i].keys(), "right propagation")
        error = PAD*((1+2*EPS)*error + 1.01*EPS + rounding)
        peak = max(peak,error)
    difference = sum(sqrt(m)*_norm(R[0][k,k] - R[16][k+SHIFT,k+SHIFT])
                     for k,m in dims[0].items())
    eta = PAD*(error + 2.**-48 + difference)
    _check(peak <= RHO_ERR and eta <= ETA, "transfer and stationarity bounds")
    gates = z["gates"]
    _check(gates.shape == (2,256,256) and gates.dtype == np.float64 and
           np.isfinite(gates).all(), "gates")
    print(f"canonical: defect {defect:.8g}, propagation {peak:.8g}, eta {eta:.8g}, "
          f"lambda >= {RHO_MIN:.8g}", flush=True)
    return T, R, gates


def prepare(path):
    """Return 16 tensor dictionaries, 17 right environments, and two raw gates."""
    data = Path(path).read_bytes()
    _check(sha256(data).hexdigest() == SOURCE, "wrong input bytes")
    _check(np.finfo(np.float64).eps == 2*U, "binary64")
    threads = threadpool_limits(limits=1, user_api="blas") if threadpool_limits else nullcontext()
    with threads, np.load(BytesIO(data), allow_pickle=False) as z:
        return _prepare(z)


if __name__ == "__main__":
    import sys
    prepare(sys.argv[1])
