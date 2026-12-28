"""Exact finite checks of the new comparison identities. No exponent fitting."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import runpy

lib = runpy.run_path(str(Path(__file__).with_name("check_spatial.py")))
require, X, neg = (lib[k] for k in ("require", "X", "neg"))


def experiments():
    s, p, H, _, _ = lib["torus"]()
    A, P, u, _ = lib["displacement"](s, p, H)
    pairs = list(product(X, repeat=2))
    checks = 0
    for x in X:
        # Sum two independent paths subject to endpoint equality.
        meet = sum(P[x][a]*P[a][z]*P[x][b]*P[b][z]
                   for a, z, b in product(X, repeat=3))
        # Sum a single closed path. No reversibility used in this sum.
        loop = sum(P[x][a]*P[a][z]*P[z][b]*P[b][x]
                   for a, z, b in product(X, repeat=3))
        row = {z: sum(P[x][a]*P[a][z] for a in X) for z in X}
        weighted = sum(row[z]**2/A[z] for z in X)
        require(0 < meet == sum(v*v for v in row.values()), "meeting")
        require(loop == A[x]*weighted and loop >= A[x]*meet, "closed path")
        require(meet/loop == 1/(A[x]*(weighted/meet)), "quotient direction")
        alpha = {z: P[x][z]/A[z] for z in X}
        for z in X:
            require(alpha[z] == alpha[neg[z]], "even source")
            majorant = sum(alpha[a]*u[lib["shift"][z][neg[a]]] for a in X)
            require(row[z] <= majorant, "one convolution")
        # Ensure the fixture distinguishes two errors in the comparison.
        require(weighted != meet and loop != meet, "degenerate data")
        checks += 1
    for a, z in pairs:
        require(P[a][z]/A[z] == P[z][a]/A[a], "symmetric inverse weight")
    return checks


def gram():
    # A centered two-vector fixture with h(i)*h(j) <= h(i-j).
    I = range(-8, 9)
    p = {i: Q(9-abs(i), 81) for i in I}
    v = {i: (Q(i), Q(i*i)-sum(p[j]*j*j for j in I)) for i in I}

    def norm2(y):
        return sum(t*t for t in y)

    def distance2(a, b):
        return norm2(t-u for t, u in zip(a, b))

    require(sum(p.values()) == 1 and
            all(sum(p[i]*v[i][l] for i in I) == 0 for l in range(2)), "mean")
    for base in (Q(6, 5), Q(7, 5), Q(3, 2)):
        def h(i):
            return base**(-abs(i))

        m = sum(p[i]*h(i) for i in I)
        mean = [sum(p[i]*h(i)*v[i][l] for i in I)/m for l in range(2)]
        var = sum(p[i]*h(i)*distance2(v[i], mean) for i in I)
        require(norm2(mean) <= var*sum(p[i]/h(i) for i in I), "weighted mean")
        require(sum(p[i]*h(i)*norm2(v[i]) for i in I) == var + m*norm2(mean),
                "variance formula")
        require(2*m*var == sum(p[i]*p[j]*h(i)*h(j)*distance2(v[i], v[j])
                               for i, j in product(I, repeat=2)) <=
                sum(p[i]*p[j]*h(i-j)*distance2(v[i], v[j])
                    for i, j in product(I, repeat=2)), "weighted Gram conversion")


def tails():
    count = 0
    for M in (4, 5, 8, 11, 16, 32, 64):
        levels = sorted(set(range(2, 100)) | {M**2, M**4, M**6})
        weights = [Q(1, M*M+s*s) for s in levels]
        normalizer = sum(weights)
        for j in range(7):
            F = [Q(1) + (s % (5+j)) + (s**2 % (7+j)) for s in levels]
            def tail(u):
                return sum(w for w, a in zip(weights, F) if a >= u)/normalizer
            mean = sum(w*a for w, a in zip(weights, F))/normalizer
            thresholds = [2**l for l in range((M*M-1).bit_length()+1)]
            peak = max(u*tail(u) for u in thresholds)
            high = sum(w*max(0, a-thresholds[-1])
                       for w, a in zip(weights, F))/normalizer
            require(peak <= mean <= 1+len(thresholds)*peak+high, "dyadic test")
            count += 1
    return count


if __name__ == "__main__":
    print(f"PASS  {experiments()} four-step loops and independent two-step meetings")
    gram()
    print("PASS  weighted Gram centering for three rational weights")
    print(f"PASS  {tails()} finite dyadic tail comparisons")
