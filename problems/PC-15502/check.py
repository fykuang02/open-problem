"""Rational enclosures for the spiral variational and endpoint energies."""
from fractions import Fraction as F
from math import factorial, isqrt

m, scale = 400, 10**10
pi_lower = F(3141592653589793, 10**15)


def arctan_sum(d, n):
    return sum(F((-1)**k, (2*k+1)*d**(2*k+1)) for k in range(n))


lo = 16*arctan_sum(5, 16)-4*arctan_sum(239, 17)
hi = 16*arctan_sum(5, 17)-4*arctan_sum(239, 16)
assert pi_lower < lo < hi < pi_lower+F(1, 10**15)
assert F(22, 7)**34/factorial(34) < F(1, 10**15)


def cos_int(t):
    x = pi_lower * F((t+m) % (2*m)-m, m)
    c = sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(17))
    return round(c*scale)


C = [cos_int(t) for t in range(2*m)]
S = C[-m//2:] + C[:-m//2]
root = isqrt(2*scale**2)
E0, E1, trial = [], [], []
for i in range(m):
    a = 2*i+1
    for j in range(m):
        b = 2*j+1
        k = (a+b) % (2*m)
        X, Y = C[a]+C[b], C[k]
        E0.append(-2*X-(6*Y)//5)
        E1.append(-X+(3*Y)//5)
        e = -(root*X)//scale
        d = 5*root*(S[a]+S[b]) + 6*scale*S[k]
        trial.append(e-(d*d)//(92*25*scale**3))

n, mu, M = F(23, 25), F(231, 100), F(17, 100)
eps = F(1, 10**8)
K = m*m*n
assert K.denominator == 1 and K % 2 == 0
# Symmetry under inversion pairs the cells, even at the last tie.
assert all(trial[i] == trial[-1-i] for i in range(m*m))
grid = F(sum(sorted(trial)[:int(K)]), m*m*scale)
spatial = F(4, 3)*F(22, 7)**2/(m*m)
quartic = 25*F(68, 25)/92**3
upper = grid + eps + spatial + quartic
print(f"Trial grid {float(grid):.9f} upper {float(upper):.9f}")
assert upper < F(-2282, 10000)


def dual(table, lam, amp):
    level = scale*lam
    assert level.denominator == 1
    z = sum(min(x-int(level), 0) for x in table)
    return F(z, m*m*scale)-eps-2*F(22, 7)*amp/(m*m)


low = dual(E0, mu, F(11, 5)) + mu*n
print(f"Uniform endpoint lower {float(low):.9f}")
assert low > F(-2277, 10000)
A = F(354, 100)
for a, b, z in [(25, 50, -30), (50, 80, 105), (80, 90, 175),
                (90, 94, 205), (94, 200, 231)]:
    left, right, lam = F(a, 100), F(b, 100), F(z, 100)
    cost = A/(100*left) + A**2/(100**3*left**2*M**2)
    val = dual(E1, lam, F(8, 5)) + mu*n + (lam-mu)*right - cost
    print(f"120 deg density [{a/100:.2f}, {b/100:.2f}] lower {float(val):.9f}")
    low = min(low, val)
assert low > F(-2277, 10000)
assert (low-upper) > 8*F(1, 20000)
print(f"Certified lower minus upper {float(low-upper):.9f}")
print("Endpoint mixtures excluded also for |t'/t - 0.6| <= 1/20000")
