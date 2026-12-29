"""PC-4464. Read the calibrated subset offline, optionally verify against arXiv."""

import hashlib
from pathlib import Path
import re
import sys
import zlib
from math import log10 as L


def stream(pdf, obj):
    raw = Path(pdf).read_bytes()
    digest = "9884f14058be796f2c940a16a6e665d7f0d8c45c8d98b4c892481edfe16a1840"
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError("Use the specified arXiv PDF")
    data = raw.split(b"\n%d 0 obj" % obj, 1)[1].split(b"stream\n", 1)[1]
    return " ".join(zlib.decompress(data).decode("latin1").split())


ns = (256, 512, 1024, 2048, 4096, 8192, 16384)


def extract(pdf):
    data = {}
    for label, obj, a, xmin, x0, x1, y0, y1, ymin in [
        ("f", 335, 1.42311, -6, 71.586, 407.297, 17.715, 164.086, -6),
        ("h", 347, 0.58731, -10, 71.801, 410.113, 17.715, 200.797, -8),
    ]:
        s = stream(pdf, obj)
        colors = list(dict.fromkeys(re.findall(r"([\d.]+ [\d.]+ [\d.]+ RG)", s)))[1:8]
        pts = re.findall(
            r"([\d.]+ [\d.]+ [\d.]+ RG) (?:1 w )?([\d.]+) ([\d.]+) m ([\d.]+) [\d.]+ [\d.]+ [\d.]+ [\d.]+ [\d.]+ c",
            s,
        )
        lines = re.findall(r"[\d.]+ [\d.]+ [\d.]+ RG (?:2.5 w 2 J )?((?:[\d.]+ [\d.]+ [ml] ){50,})S", s)
        for proto in ("UC", "OC"):
            for idx, n in enumerate(ns):
                if idx % 2:
                    continue
                if proto == "UC":
                    xy = [
                        (float(x), float(y) - 1.5)
                        for c, x, y, r in pts
                        if c == colors[idx] and float(y) < 205 and float(r) - float(x) < 0.5
                    ]
                else:
                    xy = [
                        (float(x) - 369.812, float(y))
                        for x, y in re.findall(r"([\d.]+) ([\d.]+) [ml]", lines[idx // 2])
                    ]

                def scaled(x, y):
                    return (
                        round(xmin + (7 if label == "f" else 10) * (x - x0) / (x1 - x0) + L(n) / a, 5),
                        round((y - y0) * ymin / (y1 - y0) + L(n), 5),
                    )

                p = [scaled(x, y) for x, y in xy]
                assert all(w >= x and z >= y for (x, y), (w, z) in zip(p, p[1:]))
                keep = set()
                for t in (0.05, 0.1, 0.2, 0.4, 10):
                    for e in (0, 0.01, 0.02):
                        keep.add(max(pt for pt in p if pt[0] + e <= L(t)))
                        keep.add(min(pt for pt in p if pt[0] - e >= L(t)))
                if n == 16384:
                    keep.update((x, y) for x, y in p if L(0.05) <= x <= L(0.2))
                data[label, proto, n] = sorted(keep)
    return data


# (log10 scaled x, log10 scaled cumulative), retained at brackets and test points.
data = {
    ("f", "OC", 256): [
        (-1.44893, -1.97562),
        (-1.30793, -1.79067),
        (-1.21135, -1.6613),
        (-1.03899, -1.44498),
        (-0.99395, -1.3819),
        (-0.952, -1.32664),
        (-0.44823, -0.65733),
        (-0.40253, -0.59215),
        (-0.35928, -0.53628),
        (0.83737, 1.13176),
        (1.06169, 1.42989),
    ],
    ("f", "OC", 1024): [
        (-1.51139, -2.06964),
        (-1.22421, -1.70424),
        (-0.97847, -1.37499),
        (-0.7821, -1.12023),
        (-0.71066, -1.00783),
        (-0.56526, -0.81152),
        (-0.52511, -0.75262),
        (-0.3614, -0.53917),
        (0.84699, 1.16457),
        (1.19927, 1.64925),
    ],
    ("f", "OC", 4096): [
        (-1.33675, -1.64516),
        (-1.29432, -1.63155),
        (-1.28757, -1.6056),
        (-1.24545, -1.59933),
        (-1.11944, -1.4445),
        (-0.77214, -1.08086),
        (-0.60827, -0.88583),
        (-0.38093, -0.56593),
        (-0.25739, -0.38384),
        (0.85645, 1.18618),
        (1.67682, 2.32514),
    ],
    ("f", "OC", 16384): [
        (-1.50316, -1.93131),
        (-1.14885, -1.8064),
        (-1.1236, -1.70938),
        (-1.05452, -1.63026),
        (-1.03115, -1.56332),
        (-0.98978, -1.50536),
        (-0.97731, -1.45412),
        (-0.96338, -1.40833),
        (-0.95565, -1.36701),
        (-0.92535, -1.32922),
        (-0.89693, -1.26228),
        (-0.81084, -1.23236),
        (-0.80049, -1.20432),
        (-0.78306, -1.17792),
        (-0.77564, -1.15308),
        (-0.76154, -1.12971),
        (-0.76106, -1.10729),
        (-0.75781, -1.08614),
        (-0.70495, -1.06597),
        (-0.6533, -1.02818),
        (-0.42206, -0.63027),
        (-0.41312, -0.60899),
        (-0.3877, -0.59555),
        (-0.37663, -0.57583),
        (0.96267, 1.33077),
        (0.98156, 1.35894),
        (1.0482, 1.45068),
    ],
    ("f", "UC", 256): [
        (-1.39421, -1.83777),
        (-1.28719, -1.73447),
        (-1.18652, -1.61854),
        (-1.08851, -1.49253),
        (-0.98955, -1.37226),
        (-0.89011, -1.24945),
        (-0.79147, -1.12619),
        (-0.69186, -1.00321),
        (-0.5929, -0.87942),
        (-0.49792, -0.74349),
        (-0.40076, -0.6117),
        (-0.30334, -0.47688),
        (0.91767, 1.22075),
        (1.02243, 1.35959),
    ],
    ("f", "UC", 1024): [
        (-1.42002, -1.78844),
        (-1.31218, -1.66882),
        (-1.21624, -1.54987),
        (-1.1163, -1.43505),
        (-1.01309, -1.32023),
        (-0.9134, -1.19566),
        (-0.81615, -1.06563),
        (-0.71719, -0.94413),
        (-0.62083, -0.8157),
        (-0.42373, -0.56861),
        (-0.32306, -0.44821),
        (0.88169, 1.19051),
        (0.98471, 1.33349),
        (1.08807, 1.47536),
    ],
    ("f", "UC", 4096): [
        (-1.34036, -1.52554),
        (-1.23765, -1.41167),
        (-1.11711, -1.34235),
        (-1.00453, -1.24692),
        (-0.90761, -1.12329),
        (-0.80263, -1.01376),
        (-0.70594, -0.8871),
        (-0.60959, -0.75662),
        (-0.509, -0.6391),
        (-0.40449, -0.52891),
        (-0.3061, -0.40499),
        (0.9734, 1.34708),
        (1.07547, 1.49071),
    ],
    ("f", "UC", 16384): [
        (-1.3994, -1.56062),
        (-1.29465, -1.40095),
        (-1.19325, -1.23604),
        (-1.07711, -1.17247),
        (-0.98701, -1.05236),
        (-0.87925, -0.935),
        (-0.77297, -0.82469),
        (-0.67953, -0.70856),
        (-0.56681, -0.6117),
        (-0.465, -0.48954),
        (-0.36783, -0.36866),
        (0.91486, 1.26412),
        (1.01323, 1.40263),
        (1.11163, 1.54582),
    ],
    ("h", "OC", 256): [
        (-1.3548, -1.77122),
        (-1.23148, -1.67907),
        (-0.69538, -1.31106),
        (-0.56503, -1.2158),
        (-0.31044, -1.03232),
        (0.90817, -0.10464),
        (1.27348, 0.1661),
    ],
    ("h", "OC", 1024): [
        (-1.40186, -2.00092),
        (-1.25939, -1.87822),
        (-1.01346, -1.63807),
        (-0.83195, -1.48425),
        (-0.11007, -0.88225),
        (0.66803, -0.3031),
        (0.99882, -0.07129),
        (2.0201, 0.60054),
    ],
    ("h", "OC", 4096): [
        (-1.33244, -1.9625),
        (-1.29815, -1.94388),
        (-1.28349, -1.92632),
        (-1.25786, -1.90259),
        (-1.0626, -1.71771),
        (-1.00049, -1.66139),
        (-0.97809, -1.64841),
        (-0.86044, -1.54603),
        (-0.40714, -1.15652),
        (-0.30516, -1.0783),
        (0.78446, -0.23531),
        (1.01389, -0.07399),
        (1.18234, 0.04106),
    ],
    ("h", "OC", 16384): [
        (-1.32201, -2.02764),
        (-1.19455, -1.98193),
        (-1.16313, -1.94059),
        (-1.09999, -1.90271),
        (-1.00393, -1.80592),
        (-0.93659, -1.77778),
        (-0.92459, -1.75148),
        (-0.87957, -1.72674),
        (-0.86536, -1.70319),
        (-0.83766, -1.68099),
        (-0.82876, -1.65967),
        (-0.81537, -1.63953),
        (-0.77033, -1.62021),
        (-0.75637, -1.60177),
        (-0.74851, -1.58403),
        (-0.69909, -1.5347),
        (-0.68038, -1.51954),
        (-0.67485, -1.50485),
        (-0.44149, -1.26177),
        (-0.4101, -1.24163),
        (-0.33907, -1.15271),
        (0.95273, -0.1279),
        (1.06378, -0.0509),
    ],
    ("h", "UC", 256): [
        (-1.39926, -2.05953),
        (-1.25782, -1.93355),
        (-1.12055, -1.79477),
        (-0.98003, -1.66215),
        (-0.83868, -1.52884),
        (-0.69482, -1.39574),
        (-0.55016, -1.26277),
        (-0.40051, -1.13557),
        (-0.25029, -1.00689),
        (0.84385, -0.1427),
        (1.00524, -0.02918),
        (1.16772, 0.08159),
    ],
    ("h", "UC", 1024): [
        (-1.43296, -2.15097),
        (-1.29463, -2.0139),
        (-1.16229, -1.87105),
        (-1.01485, -1.75124),
        (-0.87874, -1.61364),
        (-0.73647, -1.48561),
        (-0.59539, -1.3564),
        (-0.44955, -1.23505),
        (-0.30604, -1.10772),
        (0.91348, -0.15134),
        (1.07319, -0.03786),
    ],
    ("h", "UC", 4096): [
        (-1.35555, -2.12924),
        (-1.22682, -1.98142),
        (-1.09103, -1.84932),
        (-0.94844, -1.71976),
        (-0.81102, -1.58527),
        (-0.66013, -1.47227),
        (-0.52088, -1.34048),
        (-0.38544, -1.20052),
        (-0.24746, -1.06707),
        (0.94342, -0.1269),
        (1.10047, -0.01648),
    ],
    ("h", "UC", 16384): [
        (-1.37329, -2.48221),
        (-1.19641, -2.34395),
        (-1.09423, -2.1811),
        (-0.97472, -2.00496),
        (-0.84966, -1.85372),
        (-0.71792, -1.70402),
        (-0.57834, -1.55912),
        (-0.43806, -1.45071),
        (-0.2853, -1.33208),
        (0.97661, -0.14393),
        (1.12647, -0.03522),
    ],
}
if len(sys.argv) > 1:
    assert extract(sys.argv[1]) == data


def bounds(p, t, e):
    return max(y - e for r, y in p if r + e <= L(t)), min(y + e for r, y in p if r - e >= L(t))


def spread(label, n, t, e):
    l1, u1 = bounds(data[label, "UC", n], t, e)
    l2, u2 = bounds(data[label, "OC", n], t, e)
    return l1 - u2, u1 - l2


def value(p, t):
    x = L(t)
    return next(y + (z - y) * (x - v) / (w - v) for (v, y), (w, z) in zip(p, p[1:]) if v <= x <= w)


print("N", *ns[::2])
for label in "hf":
    for t in (0.05, 0.1, 0.2, 0.4, 10):
        print(
            label,
            t,
            "UC/OC",
            *(f"{10**(value(data[label,'UC',n],t)-value(data[label,'OC',n],t)):.3f}" for n in ns[::2]),
        )
    for proto in ("UC", "OC"):
        exps = [
            (value(data[label, proto, n], 0.2) - value(data[label, proto, n], 0.05)) / L(4)
            for n in ns[::2]
        ]
        print(label, proto, "secant exponent", *(f"{r:.3f}" for r in exps))
        q = [y - x for x, y in data[label, proto, 16384] if L(0.05) <= x <= L(0.2)]
        print(
            "N=16384 vertices",
            len(q),
            "best linear multiplicative factor",
            f"{10**((max(q)-min(q))/2):.5f}",
        )

w = (1 - 1 / 1.42311) / (1 / 0.58731 - 1)
print("weight", f"{w:.7f}")
print("N=16384 x=0.1 | e | h lower upper | f lower upper | product lower | min residual factor")
for e in (0, 0.01, 0.02):
    h = spread("h", 16384, 0.1, e)
    f = spread("f", 16384, 0.1, e)
    product = f[0] + w * h[0]
    print(e, *(f"{10**q:.5f}" for q in (*h, *f, product, product / (2 * (1 + w)))))
    assert h[1] < 0 < f[0] and product > 0

# Conditional counting experiment. Infer one-event heights from the early
# vertex lattice. The source figure does not give raw counts by packing.
from math import comb, sqrt, log
from itertools import product as cartesian

print("x=.1, nominal brackets: N Rh_low Rh_high Rf_low Rf_high P_low P_high interpolated_P")
for n in ns[::2]:
    h=spread("h",n,.1,0)
    f=spread("f",n,.1,0)
    lo,hi=(f[i]+w*h[i] for i in (0,1))
    assert ((lo <= 0 <= hi) == (n < 16384))
    def ratio(label):
        return 10**(value(data[label,'UC',n],.1)-value(data[label,'OC',n],.1))
    print(n,*(f"{10**v:.6f}" for v in (*h,*f,lo,hi)), f"{ratio('f')*ratio('h')**w:.6f}")

def lower_binomial(s,n,tail):
    if s==0:
        return 0.
    l,u=0.,1.
    for _ in range(72):
        p=(l+u)/2
        prob=sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(s,n+1))
        if prob>tail:
            u=p
        else:
            l=p
    return (l+u)/2

def poisson_ratio(u,o,mult):
    # 97.5% exact conditional rate ratio interval, assuming Poisson counts
    l=lower_binomial(u,u+o,.0125)
    h=1-lower_binomial(o,u+o,.0125)
    return mult*l/(1-l),mult*h/(1-h)

units={('h','UC'):.0004118,('h','OC'):.0010424,('f','UC'):.0030558,('f','OC'):.0039045}
ci={}
props={}
ses={}
print('N=16384, x=.1. count sensitivity, given step calibration')
for label in 'hf':
    cs={}
    k={}
    for proto in ('UC','OC'):
        curve=data[label,proto,16384]
        unit=units[label,proto]
        # Check all plotted points through x=.15 in the supplied subset.
        residues=[abs(10**y/unit-round(10**y/unit)) for x,y in curve if 10**x<=.15]
        assert max(residues)<.025
        lo,hi=[round(10**y/unit) for y in bounds(curve,.1,0)]
        k[proto]=round(10**value(curve,.1)/unit)
        cs[proto]=range(lo,hi+1)
        assert k[proto] in cs[proto]
        print(label,proto,'unit',unit,'count range',lo,hi,'representative',k[proto],'max residual',round(max(residues),5))
        packs={'UC':134,'OC':336}[proto]
        # If counts are resampled by whole equal-weight packings:
        # bootstrap Var(K*) = sum k_i^2 - K^2/M.
        K=k[proto]
        print('  bootstrap relative sd limits for count, given representative K and M',
              packs, round(sqrt(1/K-1/packs),5),round(sqrt(1-1/packs),5))
    factor=units[label,'UC']/units[label,'OC']
    bands=[poisson_ratio(u,o,factor) for u,o in cartesian(cs['UC'],cs['OC'])]
    ci[label]=min(z[0] for z in bands),max(z[1] for z in bands)
    props[label]=factor*k['UC']/k['OC']
    ses[label]=sqrt(1/k['UC']+1/k['OC'])
    print(label,'representative ratio, delta log SE, conditional 97.5% limits',
          *(round(z,6) for z in (props[label],ses[label],*poisson_ratio(k['UC'],k['OC'],factor))))
    print(label,'count-envelope conditional band',*(round(z,6) for z in ci[label]))
P=props['f']*props['h']**w
s=sqrt(ses['f']**2+(w*ses['h'])**2)
interval=[ci['f'][i]*ci['h'][i]**w for i in (0,1)]
print("P representative, independent log SE, log P/SE",*(round(x,6) for x in (P,s,log(P)/s)))
print("P Bonferroni envelope for the counting model",*(round(z,6) for z in interval))
assert interval[0]<1<interval[1]
print('No cluster-level inference from figure coordinates.')

# Exact range of bootstrap delta-method log SE across possible allocations,
# conditional on representative event counts and fixed exposures.
def cluster_limits(a,b):
    vmin=vmax=0
    for M,k,l in ((134,22,28),(336,15,8)):
        assert M>=k+l
        vmin+=a*a/k+b*b/l-(a+b)**2/M
        vmax+=(a+b)**2*(1-1/M)
    return sqrt(vmin),sqrt(vmax)

for label,a,b in [('Rh',1,0),('Rf',0,1),('P',w,1)]:
    print('whole-packing log SE possible range',label,*(round(z,6) for z in cluster_limits(a,b)))
