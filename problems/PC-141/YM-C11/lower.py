"""Independent low-label arithmetic. The unchanged high costs are from #12357."""

from collections import defaultdict
from fractions import Fraction as Q
from math import factorial, isqrt
from spectrum import step, deleted_cap

if not __debug__:
    raise RuntimeError("Enable assertions")
assert deleted_cap() < Q(".5301")


def dim(i, j):
    return (i + 1) * (j + 1) * (2 + i + j) // 2


# Taylor walks through order 120 in the scaling 120!.
v = {(0, 0): 1}
for n in range(120, 0, -1):
    z = defaultdict(int)
    z[0, 0] = factorial(120) // factorial(n - 1)
    for I, x in v.items():
        for J in step(*I):
            z[J] += x
    v = z
err = Q(6**121, 121) / (1 - Q(6, 122))
vac = v[0, 0]


def r(i, j):
    return sum(v[J] for J in step(i, j)) / (6 * (v[i, j] + err))


def lo(I):
    return v[I] / (dim(*I) * (vac + err))


def hi(I):
    return (v[I] + err) / (dim(*I) * vac)


def rt(I):
    return Q(isqrt((lo(I) * 10**30) // 1), 10**15)


def up(x):
    return Q(-((-x * 10**14) // 1), 10**14)


assert min(r(i, n - i) for n in [2, 3] for i in range(n + 1)) > Q(2, 3)
l, h, g, A, B = map(Q, ".4225317396 .4225317397 .15355 8.485281374 7.348469228".split())
t, s, x, E, V, Y, u6, u8, delta, rho, sigma = map(
    Q,
    ".659900275 .489704441 .064806659 .199590 .227555828 .590556947 1.860968 1.696753 .3384 -.417287 .042859".split(),
)
six = (2, 0)
eight = (1, 1)
F = (1, 0)
n6 = u6 * V**2 / 4
n8 = u8 * Y**2 / 8
tau = t * t + E * s * s
cvac = n6 * Q(".7") + n8 * Q(".9")
base = (n6 + n8) * max((h * hi(F) / lo(J)) ** 3 for J in step(*F))
b = (
    up(
        sum(
            Q(dim(*J), 18) * (h * (v[F] + err) * dim(*J) / (3 * v[J])) ** 3
            for J in step(*F)
        )
        - 1
    )
    / 3
)
t6 = 4 * u6 * V * l * rt(six)
t8 = Q(8, 3) * u8 * Y * l * rt(eight)
X6 = up((h * hi(F) / lo(six)) ** 3)
X8 = up((h * hi(F) / lo(eight)) ** 3)
XF = h**3
e6 = [(3 * XF + 5 * X6) / 8, X6, X8, (5 * X8 + h**6) / 6]
e8 = [(7 * X8 + h**6) / 8, X8, (XF + 3 * X6) / 4, (3 * XF + 5 * X6) / 8]
par = max(
    n6 * (up(j) - Q(3, 16) * (l * l / hi(eight)) ** 3 * d) + n8 * up(k)
    for j, k, d in zip(e6, e8, [0, 0, 1, Q(5, 6)])
)
a = Q(".215")
w = (tau * (b + a) + (cvac - par) / 3) / E
X = B * l * l
j = x * x / s
eta = (1 - w) / (2 - j / s)
d = j * eta / s
M0 = x * x / eta
Z = s - 2 * x + j
f0 = (t * t + Q(2, 3) * E * M0) * h * h / 6
f3 = 3 * n8 * up(Q(9, 8) * h**4 * Q(16, 9) / (3 * l))
v0 = 6 * n6 * up(6 * h**4)
VV = v0 * h * h
VA = v0 * up((8 * (hi(eight) / l) ** 2 + 1 / l**2 + 6 * (hi(six) / l) ** 2 + 3) / 18)
AV = (f0 + f3) * h * h - l * (t6 + t8) + 2 * cvac / 3
AA = rho + 2 * base / 3
sg = sigma + f0 * Q(3, 10**6)
fund = 1 + E * d + AA + sg + par / 3


def price(vcap, theta):
    W = 1 + 2 * h**3 * vcap
    J = E * (w + 2 * X * l * Z - (s * s - M0) * W) - tau * delta
    assert J > 0
    R = theta * J
    k0 = R * R / J
    k1 = (R - 2 * E * X * (x - j) * g) ** 2 / (
        J + 2 * E * X * Z * g
    ) - 2 * E * X * j * g
    q = (
        t * t
        - 2 * t * A * l**3
        + E * (w + M0)
        - 2 * E * X * l * (2 * x - j)
        - 2 * R
        + k0
        - tau * delta
        + VV
    )
    y = (
        -2 * t * A * l * l * g
        + 2 * E * (eta - d)
        + 4 * E * X * l * (x - j)
        + 2 * R
        + k1
        - k0
        + tau * (2 * b + delta - a)
        - VV
        + VA
        + AV
        - AA
    )
    gam = (r(1, 0) - l) / (fund - q)
    val = l - gam * q
    print(
        "q, p, y, gamma, val", float(q), float(fund), float(y), float(gam), float(val)
    )
    assert q < 0 and fund > 0 and y < 0
    return gam, val


old, _ = price(Q(".71"), Q(".966144365"))
U = Q(".477543")
G, val = price(Q(".5301"), Q(".723"))
ratio = G / old
loss = Q(".000000896")
print("Improvement in multiplier, low margin:", float(1 - ratio), float(val - U))
assert Q(".00025") < 1 - ratio < 1
assert (1 - ratio) * (Q(2, 3) - Q(".477505")) > U - Q(".477505") + loss
assert val > U + loss
print("Certified lower endpoint:", U)
