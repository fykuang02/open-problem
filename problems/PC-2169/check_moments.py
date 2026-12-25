"""Exact finite-field tests of the inverse-square ring moments.

Run python check_moments.py with standard Python 3.9 or later.
Use python check_moments.py --eighth for a longer order-eight fit.

The computation uses nested Pauli commutators, not the rational deformation.
The state is a product with one-site density (1+u*sigma_z)/2. Moments are
divided by the equal-time variance and use frequency units J*(pi/N)**2.
Reduction modulo a single prime gives consistency tests, not a proof of an
identity over the rationals or of any thermodynamic limit.
"""

import math
import sys
from collections import defaultdict
from functools import lru_cache
from itertools import product


P = 232792561


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def root(n):
    """An exact primitive n-th root in the prime field."""
    require((P - 1) % n == 0, "size unavailable")
    for a in range(2, P):
        w = pow(a, (P - 1) // n, P)
        if all(pow(w, j, P) != 1 for j in range(1, n)):
            return w
    raise AssertionError("no root")


def step(words, h):
    """i[H, X] in the Pauli basis 0,I omitted, 1=x, 2=y, 3=z."""
    out = defaultdict(int)
    for word, coefficient in words.items():
        for i, b in enumerate(word):
            if b == 0:
                continue
            # i is the unique site with an anticommuting letter.
            for j, d in enumerate(word):
                if i == j:
                    continue
                for a in (1, 2, 3) if d == 0 else (d,):
                    if a == b:
                        continue
                    changed = list(word)
                    changed[i] = a ^ b
                    changed[j] = a ^ d
                    sign = 1 if (a - b) % 3 == 1 else -1
                    out[tuple(changed)] += sign * coefficient * h[i-j]
    return {k: v % P for k, v in out.items() if v % P}


@lru_cache(None)
def changes(labels):
    """Expand into the zero-charge part of the orthogonal product basis.

    The labels 1,2,3 now mean S+, S-, sigma_z-u. The y letters contribute
    i*(S- - S+). All words at a given step have the same parity of y count,
    so the common phase i**(count_y modulo 2) cancels from the norm.
    """
    result = []
    for replacement in product(*[(1, 2) if a != 3 else (0, 3) for a in labels]):
        if replacement.count(1) != replacement.count(2):
            continue
        sign = (-1)**(labels.count(2)//2 + sum(
            a == 2 and b == 1 for a, b in zip(labels, replacement)))
        result.append((replacement, sign, replacement.count(0)))
    return result


def fixed_charge_words(words, u):
    out = defaultdict(int)
    for word, coefficient in words.items():
        sites = [i for i, a in enumerate(word) if a]
        labels = tuple(word[i] for i in sites)
        for replacement, sign, power in changes(labels):
            if power and not u:
                continue
            key = tuple((i, b) for i, b in zip(sites, replacement) if b)
            out[key] += coefficient * sign * pow(u, power, P)
    return {k: v % P for k, v in out.items() if v % P}


def spin_moments(words, n, w, u):
    """Fourier transform of the norm pairing with all translates."""
    expanded = fixed_charge_words(words, u)
    variance = (1-u*u) % P
    pair = variance * pow(4, -1, P) % P
    correlation = [0] * n
    for key, value in expanded.items():
        require(key, "derivative with nonzero trace")
        n_plus = sum(a == 1 for _, a in key)
        n_z = len(key) - 2*n_plus
        weighted = value * pow(pair, n_plus, P) * pow(variance, n_z, P) % P
        for r in range(n):
            shifted = tuple(sorted(((i+r) % n, a) for i, a in key))
            correlation[r] += weighted * expanded.get(shifted, 0)
    scale = pow(variance, -1, P)
    vals = [sum(c * pow(w, m*r, P) for r, c in enumerate(correlation)) * scale % P
            for m in range(n)]
    require(vals[0] == 0 and vals[1:] == vals[:0:-1], "conservation or reflection")
    return vals


def direct_formula(n, m, order):
    """Candidate unbiased moments for the independent checks."""
    x = m*(n-m)
    if order == 2:
        return x*(x+2), 3
    if order == 4:
        return x*(9*x**3+40*x**2+32*x-4*n**2-20), 45
    if order == 6:
        return x*(32*n**4-84*n**2*x**2-188*n**2*x+224*n**2
                  +45*x**5+322*x**4+588*x**3-316*x**2-868*x+224), 315
    raise ValueError("unknown test")


def check_polynomial(rows, order):
    # N and X=m(N-m) are symmetric generators in m and N-m.
    basis = [(i, j) for i in range(order+1) for j in range(order+1-i)]
    table = [[pow(m*(n-m), i, P) * pow(n, j, P) % P for i, j in basis] + [z]
             for n, m, z in rows]
    for col in range(len(basis)):
        pivot = next((k for k in range(col, len(table)) if table[k][col]), None)
        require(pivot is not None, "insufficient interpolation rank")
        table[col], table[pivot] = table[pivot], table[col]
        inv = pow(table[col][col], -1, P)
        table[col] = [v * inv % P for v in table[col]]
        for k, line in enumerate(table):
            if k != col and line[col]:
                table[k] = [(a - line[col]*b) % P for a, b in zip(line, table[col])]
    require(all(not any(line) for line in table[len(basis):]), "nonzero residual")
    for k, (i, j) in enumerate(basis):
        if i + j == order:
            require((order+1)*table[k][-1] % P == int(i == order), "leading coefficient")
    print(f"  order {order}  rows {len(rows)}  rank {len(basis)}  residual zero"
          f"  coefficient of X^{order} = 1/{order+1}")


def run(include_eighth):
    require(all(P % k for k in range(2, math.isqrt(P)+1)), "composite modulus")
    print(f"Prime {P} verified by trial division")
    maximum = 19 if include_eighth else 15
    highest = 8 if include_eighth else 6
    biases = (0, pow(3, -1, P))
    results = defaultdict(list)
    for n in range(2, maximum+1):
        w = root(n)
        # Half of csc^2(pi*r/N) in the finite field.
        h = [0] + [(-2*pow(w, r, P)*pow((1-pow(w, r, P))**2, -1, P)) % P
                   for r in range(1, n)]
        words = {(3,) + (0,)*(n-1): 1}
        for degree in range(1, 1 + (5 if n <= 8 else highest//2)):
            order = 2*degree
            words = step(words, h)
            require(all(word.count(2) % 2 == degree % 2 for word in words), "phase")
            for u in biases:
                vals = spin_moments(words, n, w, u)
                if u == 0:
                    expected = sum(pow(2*j-n-1, order, P) for j in range(1, n+1))
                    require((n*vals[1]-expected) % P == 0, "longest mode")
                    if order <= 6:
                        for m in range(1, n):
                            num, den = direct_formula(n, m, order)
                            require((den*vals[m]-num) % P == 0, "explicit finite formula")
                if order <= highest:
                    results[u, order].extend((n, m, vals[m]) for m in range(1, n//2+1))
    print(f"N=2..{maximum}  orders 2..{highest} even, all modes")
    print("Also orders 8 and 10 at N=2..8 for conservation, reflection and unbiased longest mode")
    print("Explicit unbiased formulas through order 6 passed")
    for u, name in zip(biases, ("0", "1/3")):
        print(f"u={name}")
        for order in range(2, highest+1, 2):
            check_polynomial(results[u, order], order)
    print("All finite-field checks passed.")


if __name__ == "__main__":
    run("--eighth" in sys.argv)
