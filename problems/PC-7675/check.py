"""Integer interval enclosure of the radius-three and radius-four TDVP shooting map.
Use Python without -O. Endpoint U means one. Bounds are outward rounded.
Floating-point values do not enter any interval calculation or acceptance test.
"""

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
import math

U = 10**18


def c(n, d=1):
    return (n * U // d, -(-n * U // d))


one = c(1)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[1], a[1] - b[0]


def mul(a, b):
    assert min(a[0], b[0]) >= 0
    return a[0] * b[0] // U, (a[1] * b[1] + U - 1) // U


def div(a, b):
    assert a[0] >= 0 and b[0] > 0, (a, b)
    return a[0] * U // b[1], (a[1] * U + b[0] - 1) // b[0]


def rt(a):
    assert a[0] >= 0, a
    return math.isqrt(a[0] * U), math.isqrt(a[1] * U) + 1


def sq(a):
    return mul(a, a)


# Enclose (-dy/ds, dz/ds, dw/ds, dt/ds) on a candidate box.
def deriv(s, y, z, w, m):
    q = sq(s)
    xx = mul(sub(sub(one, q), mul(c(m), sq(y))), c(1, 2))
    x = rt(xx)
    r = sub(sub(one, mul(c(m), sq(w))), mul(c(2), sq(z)))
    B = sub(r, xx)
    P = add(B, sq(z))
    Q = add(sub(q, sq(z)), xx)
    n = sub(Q, sq(w))
    p = sub(P, sq(y))
    M = add(p, sq(w)) if m == 2 else one
    if m == 1:
        p = n
    R = rt(div(mul(n, P), mul(Q, B)))
    D = add(mul(c(2), x), mul(c(m), mul(y, R)))
    if s[0] == 0:
        f = (U - sq(s)[1], U)  # z <= s^2
    else:
        f = sub(one, sq(div(z, s)))
    assert min(f[0], n[0], x[0], y[0], p[0], B[0]) > 0
    G = div(rt(div(B, mul(f, r))), D)
    if s[0] == 0:
        assert G[1] < U  # z'=s*G prevents crossing z=s^2
    return (
        div(mul(s, R), D),
        mul(s, G),
        div(rt(div(mul(mul(B, p), Q), mul(P, r))), mul(f, D)),
        div(
            rt(div(mul(M, mul(P, Q)), mul(mul(B, p), n if m == 2 else one))), mul(f, D)
        ),
    )


def go(lo, hi, N, m=1):
    h = c(1, N)
    y = (c(lo, 100000)[0], c(hi, 100000)[1])
    z = w = t = c(0)

    hits = []
    for j in range(N * 928 // 1000):
        s = (c(j, N)[0], c(j + 1, N)[1])
        # simple box
        Y = (y[0] - 3 * h[1], y[1])
        W = (w[0], w[1] + 3 * h[1])
        Z = (z[0], z[1] + 3 * h[1] if j >= 5 else sq(s)[1])
        dy, dz, dw, dt = deriv(s, Y, Z, W, m)
        assert max(dy[1], dw[1], dz[1]) < 3 * U
        if j < 5:
            assert z[1] + mul(dz, h)[1] < sq(s)[1]
        diff = sub(sq(s), sub(sub(one, mul(c(2), sq(Z))), mul(c(m), sq(W))))
        if diff[1] >= 0:
            if diff[0] > 0:
                break
            hits.append((j, sub(Y, W), t, add(t, mul(h, dt))))
        y = sub(y, mul(h, dy))
        z = add(z, mul(h, dz))
        w = add(w, mul(h, dw))
        t = add(t, mul(h, dt))
    else:
        raise Exception("not done")

    assert hits and hits[0][0] > 0
    return (
        min(v[1][0] for v in hits),
        max(v[1][1] for v in hits),
        hits[0][2][0],
        hits[-1][3][1],
    )


def floor5(v):
    return v * 100000 // U


def ceil5(v):
    return -floor5(-v)


def fmt5(v):
    return f"{v//100000}.{v%100000:05d}" if v >= 0 else "-" + fmt5(-v)


def bracket(a, b):
    return "[" + fmt5(floor5(a)) + ", " + fmt5(ceil5(b)) + "]"


for m, a, b in [(1, 60550, 60850), (2, 51950, 52450)]:
    print("Radius", m + 2)
    L = go(a, a, 64000, m)
    H = go(b, b, 64000, m)
    print("  lower endpoint residual", bracket(L[0], L[1]))
    print("  upper endpoint residual", bracket(H[0], H[1]))
    assert L[1] < 0 < H[0]
    # Cover the entire parameter interval, verifying existence up to q=r
    chunks = [go(lo, lo + 50, 14000, m) for lo in range(a, b, 50)]
    loT = min(v[2] for v in chunks)
    hiT = max(v[3] for v in chunks)
    print("  period", bracket(4 * loT, 4 * hiT))
    # Squared single-block overlap with the uniform W state at each endpoint
    for param in (a, b):
        y = c(param, 100000)
        x = rt(div(sub(one, mul(c(m), sq(y))), c(2)))
        F = div(sq(add(mul(c(2), x), mul(c(m), y))), c(m + 2))
        assert F[0] > c(997, 1000)[1]
        print("  y", fmt5(param), "overlap squared", bracket(*F))
print("All interval inclusions and strict endpoint signs passed.")
