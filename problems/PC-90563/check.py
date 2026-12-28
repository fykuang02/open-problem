"""PC-90563. Independent path counts, tile weights and endpoint tests."""
from collections import defaultdict
from fractions import Fraction as Q
from math import comb, factorial, pi, sqrt


def euler(N):
    # Secant and tangent numbers by putting the largest element at a peak.
    a = [1, 1]
    for n in range(2, N + 1):
        a.append(sum(comb(n - 1, k) * a[k] * a[n - 1 - k]
                     for k in range(1, n, 2)))
    return [Q(x, factorial(i)) for i, x in enumerate(a)]


def tile(X, M, b):
    # X has 1 for every completed move, in physical site order.
    i, a = 0, Q(1)
    while i < 2 * M:
        if (X >> i) & 1 == 0:
            i += 1
            continue
        j = i
        while (X >> j) & 1:
            j += 1
        assert i % 2 == 0 and (j == 2 * M or j % 2 == 1)
        a *= b[j - i]
        i = j
    return a


def nexts(x, L):
    for i in range(L):
        if x & (1 << i):
            continue
        if i % 2 and (not x & (1 << (i - 1)) or
                      (i + 1 < L and not x & (1 << (i + 1)))):
            continue
        yield x | (1 << i)


def exact(M):
    L = 2 * M
    b = euler(L)
    vec = {0: 1}
    count = 0
    for n in range(L):
        nxt = defaultdict(int)
        count += len(vec)
        for x, a in vec.items():
            assert Q(a, factorial(n)) == tile(x, M, b)
            for y in nexts(x, L):
                nxt[y] += a
        z = sum(a * a for a in vec.values())
        zn = sum(a * a for a in nxt.values())
        back = {x: sum(nxt[y] for y in nexts(x, L)) for x in vec}
        residual = Q(sum(y * y for y in back.values()), zn) - Q(zn, z)
        R = {x: Q(back[x], a * (n + 1)) for x, a in vec.items()}
        mean = sum(vec[x]**2 * R[x] for x in vec) / z
        variance = sum(vec[x]**2 * (R[x] - mean)**2 for x in vec) / z
        assert residual == variance * Q((n + 1)**2 * z, zn)
        if n == 1:
            assert residual == Q(M - 1, M * (2 * M * (M - 1) + 1))
        vec = nxt
    assert vec == {(1 << L) - 1: factorial(L) * b[L]}
    return count + 1


def scaled(M):
    # Scaled b and d by exact alternating counts through 24.
    b = euler(24)
    lam = 4 / pi**2
    h = 2 * sqrt(lam)
    c = [0] + [float(b[2*p - 1]) / lam**p for p in range(1, 13)]
    d = [float(b[2*p]) / lam**p for p in range(13)]
    C = sum((x/2 - 1)**2 for x in c[1:])
    D = sum((x/h - 1)**2 for x in d)
    c.extend([2.] * (M - 12))
    d.extend([h] * (M - 12))
    # k=1 coefficient sum over the single cut, with p=M-i.
    k1 = sum((c[i] * d[M-i] / d[M] - 2)**2 for i in range(1, M+1))
    total = sum(c[i] * d[M-i] / d[M] - 2 for i in range(1, M+1))
    z = sum((c[i] * d[M-i] / d[M])**2 for i in range(1, M+1))
    # Backward image of the unique final state is all ones.
    leakage = k1 / 4 - (2 * total + k1)**2 / (4 * z)
    assert abs(leakage - C - D) < 1 / M
    print(f"M={M} last residual squared {leakage:.10f}, limit {C+D:.10f}")
    if M <= 800:
        # k=2. Either two missing additions or one unmade deletion and
        # the corresponding boundary addition. All weights divide by d[M]^2.
        z2 = (d[M-1]/(lam*d[M]))**2
        first = second = 0.
        for i in range(1, M):
            for j in range(1, M+1-i):
                p = M-i-j
                a = c[i]*c[j]*d[p]/d[M]
                b = (c[i+j]*d[p] + c[i]*d[j+p])/d[M] - a
                z2 += a*a
                first += a*b
                second += b*b
        penult = (second - first**2/z2)/z
        assert abs(penult - 5*C - D) < 4/M
        print(f"M={M} penultimate residual squared {penult:.10f}, limit {5*C+D:.10f}")


if __name__ == "__main__":
    print("Exact shell and tile tests, L=2,4,...,18")
    print("States per chain", [exact(M) for M in range(1, 10)])
    for M in (80, 800, 8000):
        scaled(M)
