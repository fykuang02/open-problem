"""Small deterministic checks for PC-15450."""
from itertools import product
from math import cosh, exp, prod, sqrt, pi


def schedules():
    left = 2
    for r in range(2, 5):
        assert left >= r
        n = r*r-r
        visited = set()
        prev = 0
        for k in range(2**n):
            val = k ^ (k >> 1)
            if k:
                left += 1
                assert (prev ^ val).bit_count() == 1
            prev = val
            visited.add(val)
        assert prev.bit_count() == 1 and visited == set(range(2**n))
        left += 1
        print("R", r, "words", len(visited), "last reset interval", (-left, r))


def finite_cavity():
    # Two incident bonds to each of two cavity spins, two fixed exterior
    # bonds and a nonuniform four-point law on the two cavity spins.
    sig = (0.4, 0.2, 0.3, 0.8, 0.1, 0.6)
    beta = 0.7
    spins = list(product((-1, 1), repeat=2))
    weights = (0.1, 0.3, 0.2, 0.4)

    def coeffs(a, x):
        return (a[0]*x[0], a[0]*x[1], a[1]*x[0], a[1]*x[1], a[0], -a[1])

    def z(a, signs):
        return sum(w*exp(beta * sum(c*q*t for c, q, t in
                                   zip(coeffs(a, x), signs, sig)))
                   for w, x in zip(weights, spins))

    s = spins[1]
    for a in spins:
        ratio = sum(z(a, q)/z(s, q) for q in product((-1, 1), repeat=6)) / 64
        bound = sum(wx*wy*prod(cosh(beta*t*(c-d)) for t, c, d in
                                zip(sig, coeffs(a, x), coeffs(s, y)))
                    for wx, x in zip(weights, spins) for wy, y in zip(weights, spins))
        assert ratio <= bound + 1e-12 <= exp(2*beta**2*sum(t*t for t in sig)) + 1e-10
        print("a", a, "mean ratio %.6f two-copy bound %.6f" % (ratio, bound))


def groups():
    for alpha in (1.25, 1.5, 1.75, 2.0):
        for r in (64, 512, 4096):
            k = int(r**(alpha-1))
            variances = [0.0] * k
            for i in range(r):
                variances[i % k] += (r+1+i)**(-alpha)
            mean = sqrt(2/pi)*sum(map(sqrt, variances))
            assert 0.1 < mean < 1 and sum(variances) <= r**(1-alpha)
        print("alpha", alpha, "R", r, "critical aligned mean %.6f" % mean)


if __name__ == "__main__":
    schedules()
    finite_cavity()
    groups()
