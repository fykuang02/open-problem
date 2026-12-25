"""Independent finite-field check of biased transverse response.

Run python check_transverse.py with standard Python 3.9 or later.
Probability of an up spin is p=(1+u)/2. The operator propagated is S+,
and the final pairing uses S-. Frequencies are in units J*(pi/N)**2.
Odd moments test the sign of the skewness. This is a finite consistency
test modulo one prime, not a proof over the reals.
"""

from collections import defaultdict
from math import comb, isqrt


P = 232792561
HALF = pow(2, -1, P)


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def root(n):
    for a in range(2, P):
        w = pow(a, (P-1)//n, P)
        if pow(w, n, P) == 1 and all(pow(w, k, P) != 1 for k in range(1, n)):
            return w
    raise AssertionError("primitive root")


def local_commutators(u):
    """Exact two-site commutator table in a biased orthogonal basis.

    The four letters are I, S+, S-, Z=sigma_z-u. Build left and right
    products directly using spin-half multiplication.
    """
    p = (1+u)*HALF % P
    product = {(0, j): {j: 1} for j in range(4)}
    product.update({(j, 0): {j: 1} for j in range(4)})
    product.update({
        (1, 1): {}, (2, 2): {},
        (1, 2): {0: p, 3: HALF},
        (2, 1): {0: 1-p, 3: -HALF},
        (3, 1): {1: 1-u}, (1, 3): {1: -1-u},
        (3, 2): {2: -1-u}, (2, 3): {2: 1-u},
        (3, 3): {0: 1-u*u, 3: -2*u},
    })
    # Four times S_i dot S_j, omitting the constant.
    exchange = [(3, 3, 1), (1, 2, 2), (2, 1, 2), (3, 0, u), (0, 3, u)]
    table = {}
    for a in range(4):
        for b in range(4):
            change = defaultdict(int)
            for x, y, c in exchange:
                for left, right, sign in [((x, a), (y, b), 1), ((a, x), (b, y), -1)]:
                    for i, ci in product[left].items():
                        for j, cj in product[right].items():
                            change[i, j] += sign*c*ci*cj
            table[a, b] = [(i, j, c % P) for (i, j), c in change.items() if c % P]
    return table


def next_words(words, table, h):
    out = defaultdict(int)
    for word, coeff in words.items():
        for i, a in enumerate(word):
            if not a:
                continue
            for j, b in enumerate(word):
                if j == i or (b and j < i):
                    continue
                for x, y, local in table[a, b]:
                    target = list(word)
                    target[i], target[j] = x, y
                    out[tuple(target)] += coeff*h[i-j]*local
    return {key: z % P for key, z in out.items() if z % P}


def moments(n, u, table):
    p = (1+u)*HALF % P
    w = root(n)
    # h[d] is csc^2(pi*d/N)/4, as the local table includes a factor four.
    h = [0] + [(-pow(w, d, P) * pow((1-pow(w, d, P))**2, -1, P)) % P
               for d in range(1, n)]

    def pairing(left, right):
        # A charge +1 word has one more S+ than S-. After normalization
        # by 1-p, every matched pair contributes p*(1-p).
        corr = [0]*n
        for key, coeff in left.items():
            require(key.count(1) == key.count(2)+1, "spin charge")
            weight = coeff * pow(p*(1-p), key.count(2), P) * pow(1-u*u, key.count(3), P)
            weight %= P
            for r in range(n):
                corr[r] += weight*right.get(key[r:]+key[:r], 0)
        vals = [sum(c*pow(w, m*r, P) for r, c in enumerate(corr)) % P for m in range(n)]
        require(vals[0] == 0 and vals[1:] == vals[:0:-1], "conservation or reflection")
        return vals

    # ad_H is self-adjoint for a product state commuting with H.
    previous = {(1,) + (0,)*(n-1): 1}
    for degree in range(1, 4):
        new = next_words(previous, table, h)
        yield 2*degree-1, pairing(previous, new)
        yield 2*degree, pairing(new, new)
        previous = new


def beta_moment(u, order):
    """Moment of 2*B-1 for B distributed as Beta(1+u,1-u)."""
    result, power = 0, 1
    for k in range(order+1):
        result += (-1)**(order-k) * comb(order, k) * 2**k * power
        power = power*(1+u+k)*pow(2+k, -1, P) % P
    return result % P


def interpolate(data, order, u):
    powers = [(i, j) for i in range(order+1) for j in range(order+1-i)]
    rows = [[pow(m*(n-m), i, P)*pow(n, j, P) % P for i, j in powers]+[value]
            for n, m, value in data]
    for j in range(len(powers)):
        k = next((k for k in range(j, len(rows)) if rows[k][j]), None)
        require(k is not None, "insufficient rank")
        rows[j], rows[k] = rows[k], rows[j]
        inv = pow(rows[j][j], -1, P)
        rows[j] = [z*inv % P for z in rows[j]]
        for i, line in enumerate(rows):
            if i != j and line[j]:
                rows[i] = [(a-line[j]*b) % P for a, b in zip(line, rows[j])]
    require(all(not any(row) for row in rows[len(powers):]), "nonzero residual")
    answer = beta_moment(u, order)
    for k, (i, j) in enumerate(powers):
        if i+j == order:
            require(rows[k][-1] == (answer if j == 0 else 0), "leading coefficient")
    print(f"  order {order}  rank {len(powers)}  zero residual  Beta moment mod P = {answer}")


if __name__ == "__main__":
    require(all(P % d for d in range(2, isqrt(P)+1)), "modulus is composite")
    print(f"Prime {P} verified by trial division")
    print("N=2..15, all Fourier modes, orders 1..6, S+ evolved with S- probe")
    for numerator, denominator in [(1, 3), (-3, 5), (0, 1)]:
        bias = numerator*pow(denominator, -1, P) % P
        transitions = local_commutators(bias)
        rows = defaultdict(list)
        for size in range(2, 16):
            for degree, values in moments(size, bias, transitions):
                rows[degree].extend((size, m, values[m]) for m in range(1, size//2+1))
        print(f"u={numerator}/{denominator}, {len(rows[1])} rows per degree")
        for degree, samples in rows.items():
            interpolate(samples, degree, bias)
    print("All finite-field checks passed.")
