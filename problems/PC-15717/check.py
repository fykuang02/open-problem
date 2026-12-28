"""PC-15717. Fig. 4 of arXiv:1503.08698v1, including clipped vector paths."""

import hashlib
from pathlib import Path
import re
import sys
from math import log, sqrt
from statistics import mean


def stream(pdf, obj):
    raw = Path(pdf).read_bytes()
    digest = "5e6a8fb842840e05dde805f3cd0bffd248e38abd5c83c1a79fcff76601801b0b"
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError("Use the specified arXiv PDF")
    data = raw.split(b"\n%d 0 obj" % obj, 1)[1].split(b"stream\n", 1)[1]
    return " ".join(data.split(b"endstream")[0].decode("latin1").split())


def curves(pdf, n):
    s = stream(pdf, n)
    paths = re.findall(r"[\d.]+ [\d.]+ [\d.]+ SC ((?:[\d.]+ -?[\d.]+ [ml] ){40,})S", s)
    freeze = re.findall(r"re h W n ([\d.]+) ([\d.]+) m [\d.]+ [\d.]+ [\d.]+ [\d.]+ [\d.]+ [\d.]+ c", s)

    def cal(x, y):
        g = 30 + (float(x) - 907.99) * 60 / (5871.97 - 907.99)
        z = (
            (2880 - float(y)) * 0.4 / (2880 - 719.98)
            if n == 253
            else 2 + (2490 - float(y)) * 10 / (2490 - 423)
        )
        return g, z

    marks = [cal(float(x) - 80, y) for x, y in freeze][::-1]
    raw = [[cal(x, y) for x, y in re.findall(r"([\d.]+) (-?[\d.]+) [ml]", path)] for path in paths]
    return marks, raw


rates = (0.033, 0.020, 0.011, 0.0060, 0.0023, 0.0011, 0.00037, 0.000042)
centers = (67.3, 70.3, 73, 80, 90, 94, 96, 97)


def extract(pdf):
    results = {}
    for n in (253, 254):
        marks, raw = curves(pdf, n)
        assert len(marks) == len(raw) == len(rates)

        def line(q, t):
            return next(
                y + (z - y) * (t - x) / (w - x) for (x, y), (w, z) in zip(q, q[1:]) if x <= t <= w
            )

        for i, (mark, p) in enumerate(zip(marks, raw)):
            assert all(b > a for (a, _), (b, _) in zip(p, p[1:]))
            if n == 254:
                # Distinguish displayed and above-frame ordinates at the late slice.
                for t in [96 + j / 10 for j in range(-5, 6)]:
                    assert (line(p, t) > 2 + 2460 * 10 / 2067) == (i >= 5)

            def window(g):
                return mean(line(p, g + j / 10) for j in range(-5, 6))

            results[n, i] = tuple(round(v, 6) for v in [*mark, *map(window, centers)])
    return results


def lengths(n, t):
    j = 1 if t == "hat" else centers.index(t) + 2
    return [results[n, i][j] ** (-0.5 if n == 253 else 0.5) for i in range(8)]


def slope(ell, npts=8):
    x = [-log(r) for r in rates[:npts]]
    return sum((u - mean(x)) * log(y) for u, y in zip(x, ell)) / sum((u - mean(x)) ** 2 for u in x)


def check_power(n, t, i, j, k, e, v=0.05, m=7):
    # Middle rate j takes its least possible increment, neighbors their largest.
    start, end = lengths(n, t), lengths(n, 96)

    def upper(l):
        return start[l] * (1 - e), end[l] * (1 + e), rates[l] * (1 + v)

    a = upper(i)
    b = (start[j] * (1 + e), end[j] * (1 - e), rates[j] * (1 - v))
    c = upper(k)
    assert a[0] < b[0] < c[0] and a[1] < b[1] < c[1] and b[1] > b[0]
    fast, mid, slow = [r * (y**m - x**m) for x, y, r in (a, b, c)]
    assert fast < mid and slow < mid
    print("order check passes", n, t, "length tolerance", e, "rate tolerance", v)
    print("fast upper, middle lower, slow upper at m=7", *(f"{q:.5f}" for q in (fast, mid, slow)))


# (object, rate index) maps to freeze Gamma, freeze observable, then
# the mean observable for each center. Object 254 includes clip-external data.
results = {
    (253, 0): (
        30.278124,
        0.40907,
        0.316162,
        0.307507,
        0.301404,
        0.28455,
        0.259229,
        0.242184,
        0.230297,
        0.230759,
    ),
    (253, 1): (
        41.374059,
        0.378885,
        0.294805,
        0.284677,
        0.271859,
        0.255896,
        0.233955,
        0.221607,
        0.210678,
        0.205627,
    ),
    (253, 2): (
        50.427278,
        0.341478,
        0.288759,
        0.275794,
        0.258983,
        0.24034,
        0.213735,
        0.192558,
        0.184183,
        0.180003,
    ),
    (253, 3): (
        55.890636,
        0.300553,
        0.248787,
        0.245907,
        0.243673,
        0.205,
        0.176957,
        0.162486,
        0.158603,
        0.149619,
    ),
    (253, 4): (
        61.305646,
        0.27296,
        0.254709,
        0.229297,
        0.21667,
        0.190651,
        0.147384,
        0.127105,
        0.115092,
        0.11108,
    ),
    (253, 5): (
        63.578016,
        0.256849,
        0.235657,
        0.205764,
        0.186787,
        0.146596,
        0.105667,
        0.092714,
        0.086323,
        0.084188,
    ),
    (253, 6): (
        65.451513,
        0.229257,
        0.212379,
        0.190321,
        0.156128,
        0.120607,
        0.084954,
        0.07621,
        0.076124,
        0.073145,
    ),
    (253, 7): (
        66.756917,
        0.180369,
        0.173442,
        0.130252,
        0.102839,
        0.058391,
        0.042449,
        0.039402,
        0.035832,
        0.037339,
    ),
    (254, 0): (
        30.278124,
        2.65312,
        3.461653,
        3.465862,
        3.65053,
        4.082717,
        4.619925,
        5.015522,
        5.0422,
        5.16999,
    ),
    (254, 1): (
        41.374059,
        2.740203,
        3.86831,
        4.038968,
        4.078925,
        4.594491,
        5.443892,
        5.783338,
        6.35152,
        6.643376,
    ),
    (254, 2): (
        50.427278,
        3.112724,
        3.958287,
        4.185411,
        4.42192,
        4.951138,
        5.847349,
        6.508123,
        6.879218,
        7.489715,
    ),
    (254, 3): (
        55.890636,
        3.644896,
        4.547087,
        4.731672,
        4.960213,
        6.121201,
        7.273231,
        8.348314,
        8.833182,
        9.092612,
    ),
    (254, 4): (
        61.305646,
        4.177068,
        4.534012,
        5.108269,
        5.525361,
        6.60152,
        9.449638,
        11.138872,
        11.603918,
        13.184037,
    ),
    (254, 5): (
        63.578016,
        4.375423,
        4.849573,
        5.731655,
        6.449176,
        8.562218,
        13.11897,
        15.61327,
        16.177509,
        16.789741,
    ),
    (254, 6): (
        65.451513,
        5.062409,
        5.505648,
        6.416212,
        7.998568,
        10.686936,
        16.295379,
        18.743419,
        19.885517,
        20.628718,
    ),
    (254, 7): (
        66.756917,
        6.62506,
        6.907049,
        8.804761,
        11.064248,
        17.871127,
        26.531817,
        29.580249,
        31.940697,
        32.56495,
    ),
}
if len(sys.argv) > 1:
    assert extract(sys.argv[1]) == results

print("rates per second", *rates)
print("freeze Gamma", *(results[253, i][0] for i in range(8)))
for n in (253, 254):
    print(
        "defect spacing" if n == 253 else "domain proxy (full paths, including points beyond plot frame)"
    )
    print("Gamma | lengths from fastest to slowest | all-rate slope | fastest-five slope")
    for t in ("hat", *centers):
        z = lengths(n, t)
        print(t, *(f"{y:.4f}" for y in z), f"| {slope(z):.5f} {slope(z,5):.5f}")
    z0 = lengths(n, "hat")
    zm = lengths(n, 70.3)
    zf = lengths(n, 96)
    print("gain", *(f"{y/x:.3f}" for x, y in zip(z0, zf)))
    print("slope increments: hat to melting, melting to 96, hat to 96")
    print(*(f"{slope(y)-slope(x):.5f}" for x, y in [(z0, zm), (zm, zf), (z0, zf)]))
    v = [r * (b * b - a * a) for r, a, b in zip(rates, zm, zf)]
    print("squared length test: largest to smallest weighted increment", f"{max(v)/min(v):.3f}")

x = [-log(r) for r in rates]
assert all(t > mean(x) for t in x[-3:])
print(
    "domain slope lower using only A >= 13.9 for 3 slowest at Gamma 96",
    f"{slope(lengths(254,96)[:5]+[sqrt(13.9)]*3):.5f}",
)
print(
    "max slope-change perturbation for 5% independent length errors",
    f"{log(1.05/.95)*sum(abs(u-mean(x)) for u in x)/sum((u-mean(x))**2 for u in x):.6f}",
)
check_power(253, 80, 3, 5, 6, 0.025)
check_power(254, 70.3, 0, 5, 7, 0.045)
