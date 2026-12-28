"""Checks of the endpoint algebra and the collective-flip example, standard library."""
from cmath import exp as cexp
from itertools import product
from math import ceil, exp, log, sqrt


def mul(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def endpoint_test():
    # H = diag(0, 1.7), unnormalized. The common normalization cancels.
    def evolve(z):
        return [[1, 0], [0, cexp(-1.7*z)]]

    beta = 1.3
    matrices = [[[0, 1], [1, 0]], [[0.4, -0.2j], [0.7, 0]],
                [[0, 1j], [1, 0]], [[1, 0], [0, -1]]]
    shifts = [0.1, -0.73, 4.3, -1.29]
    for split in range(len(matrices)+1):
        w = evolve(0)
        v = evolve(0)
        last = 0
        for j, (b, y) in enumerate(zip(matrices, shifts)):
            z = (0 if j < split else beta) + 1j*y
            w = mul(b, mul(evolve(z-last), w))
            last = z
            if j == split:
                v = mul(evolve(beta), v)
            v = mul(mul(evolve(-1j*y), b), mul(evolve(1j*y), v))
        if split == len(matrices):
            v = mul(evolve(beta), v)
        w = mul(evolve(beta-last), w)
        assert max(abs(w[i][j]-v[i][j]) for i, j in product(range(2), repeat=2)) < 1e-13
    print("Endpoint factorization passed for all five splits of four insertions.")


def witness():
    for q in (2, 4, 8):
        for i, j, k, l in product(range(q), repeat=4):
            # P^T_C[i,j;k,l] = P[i,l;k,j]
            actual = int(i == l > 0 and k == j > 0)/(q-1)
            swap = int(i > 0 and j > 0 and (i, j) == (l, k))/(q-1)
            assert actual == swap
    print("Partial transpose equals restricted swap divided by Schmidt rank for d=2, n=1,2,3.")



def growing_words():
    # Each term sequence in the ordinary Taylor series has a unique
    # decomposition into heat segments and boundary insertions.
    # In the ordered-time integral the monomial prod(t_i^a_i/a_i!)
    # for a_i heat terms per segment integrates to T^m/m! at total order m.
    supports = ((0, 2), (1, 3), (2,), (2, 3), (3, 4), (0, 1, 5), (4, 5))
    sites = frozenset(range(6))
    initial = (frozenset(range(3)), frozenset(), frozenset(range(3, 6)))

    def inside(x, w):
        return any(x <= part for part in w)

    def grow(x, w):
        seen = x | w[1]
        middle = frozenset(range(min(seen), max(seen)+1))
        return w[0]-middle, middle, w[2]-middle

    def enumerate_segments(order, w, prefix):
        # Pick any number of noncrossing heat terms, then a crossing term.
        within = tuple(x for x in terms if inside(x, w))
        outside = tuple(x for x in terms if not inside(x, w))
        for t in range(order+1):
            for local in product(within, repeat=t):
                if t == order:
                    yield prefix+local
                else:
                    for x in outside:
                        yield from enumerate_segments(order-t-1, grow(x, w), prefix+local+(x,))

    terms = tuple(frozenset(x) for x in supports)
    count = 0
    for order in range(6):
        strings = list(enumerate_segments(order, initial, ()))
        assert len(strings) == len(set(strings)) == len(terms)**order
        for string in strings:
            w = initial
            earlier = frozenset()
            cost = 0
            for x in string:
                if not inside(x, w):
                    old = w[1]
                    w = grow(x, w)
                    assert old < w[1] and x <= w[1]
                    cost += max(x)-min(x)+1
                if x <= w[1]:
                    earlier = earlier | x
                else:
                    # All exterior terms commute past earlier interior terms.
                    assert x.isdisjoint(earlier)
                assert earlier <= w[1] and len(w[1]) <= cost
                assert w[0] | w[1] | w[2] == sites
            count += 1
    print(f"{count} Taylor words through degree five decomposed uniquely with disjoint reorderings.")


def finite_test():
    # Reproducible 5-qubit Gibbs matrix, with all contained translates.
    n, r, length, energy, eps, gamma = 2, 1, 5, 2.0, 0.3, 0.1
    size = 2**length
    lam = lambda k: eps*exp(-gamma*(2*k+ceil(k/4)))
    # Shift by E*length so the Taylor series has nonnegative entries.
    generator = [{i: energy*(length-i.bit_count())} for i in range(size)]
    terms = 0
    for k in range(1, n+1):
        gap = ceil(k/4)
        for a in range(length-2*k-gap+1):
            both = lambda x: (x << a) | (x << (a+k+gap))
            active = both((1 << k)-1)
            amp = lam(k)/sqrt((1 << k)-1)
            terms += 1
            for i in range(size):
                if i & active:
                    continue
                for word in range(1, 1 << k):
                    j = i | both(word)
                    generator[i][j] = generator[i].get(j, 0.)+amp
                    generator[j][i] = generator[j].get(i, 0.)+amp
    assert terms == 4
    base = [[float(i == j) for j in range(size)] for i in range(size)]
    for k in range(90, 0, -1):
        base = [[float(i == j)+sum(v*base[p][j] for p, v in row.items())/k
                 for j in range(size)] for i, row in enumerate(generator)]
    zfull = sum(base[i][i] for i in range(size))*exp(-length*energy)
    num = 0.
    for mid in (0, 1):
        inds = [x | (mid << n) | (x << (n+r)) for x in (1, 2, 3)]
        num += sum(base[i][j] for i in inds for j in inds)/3
    num *= exp(-length*energy)
    z = 1+exp(-energy)
    sbox = 3*lam(1)+lam(2)
    assert zfull <= z**length*exp(sbox)
    num_bound = z**r*lam(n)**2*exp(-2)/(4*energy**2*n**2)
    assert num >= num_bound > 0
    print(f"5 sites with 4 translated flips. Z = {zfull:.10f}")
    print(f"Projected numerator = {num:.10g}, two-insertion lower bound = {num_bound:.10g}")


def slope():
    d, eta, mu, gamma, energy, eps = 2, .25, .05, .1, 8., 1e-4
    assert mu < gamma < log(d)/(2*(2+eta))
    q = exp(-2*gamma)
    upper_s = 2*eps*q/(1-q)**2
    z = 1+(d-1)*exp(-energy)
    rate = log(d)-2*gamma*(2+eta)-2*log(z)-(2+eta)*upper_s
    assert rate > .23
    n = 1000
    hull = 2*n+ceil(eta*n)
    lower = (log(d**n-1)+2*log(eps)-2*gamma*hull-2-log(4*energy**2*n**2)
             -2*n*log(z)-hull*upper_s)
    assert lower > 180
    print(f"Qubit example with mu={mu}, gamma={gamma}, eta={eta}, E=8, epsilon={eps:g}")
    print(f"Lower slope estimate = {rate:.8f}, log negativity lower bound at n=1000 = {lower:.6f}")


if __name__ == "__main__":
    endpoint_test()
    witness()
    growing_words()
    finite_test()
    slope()
