"""Standalone integer disproof of E(2.3) < 0.095, independent of the cusp proof.

Let x=exp(-2*kappa) in [0,1]. For kappa>0 and r>=2, f_r increases
with x since y*coth(y) is increasing. On x in [n/G,(n+1)/G] enclose
f_r between the rounded lower and upper endpoint values. Each p_r is
enclosed by another interval of length 1/B. Sum the distances between
intervals for the first 200 r only. All omitted terms are nonnegative.
"""
B = 10**9
G = 1024
indices = range(2, 201)


def p_floor(r):
    lo, hi = 0, B
    while hi - lo > 1:
        m = (lo + hi) // 2
        if m**10 * r**23 <= B**10:
            lo = m
        else:
            hi = m
    return lo


def f_floor(n, r):
    if n == G:
        return B // r**2
    return B * (n * G)**(r-1) * (G-n)**2 // (G**r - n**r)**2


def verify():
    powers = [p_floor(r) for r in indices]
    left = [0] * len(powers)
    best = None
    for n in range(1, G+1):
        right = [f_floor(n, r) for r in indices]
        lower = sum(max(0, l-p-1, p-u-1) for l,p,u in zip(left, powers, right))
        best = lower if best is None else min(best, lower)
        left = right
    if best * 1000 <= 95 * B:
        raise ArithmeticError("No contradiction certified")
    print(f"At alpha=2.3 the first 200 terms alone sum to at least {best}/{B} for all kappa.")


if __name__ == "__main__":
    verify()
