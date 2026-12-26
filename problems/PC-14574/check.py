"""Exact rational certificates for the four-body relative sectors."""
from fractions import Fraction as Q
from math import comb


def matrix(l):
    return [[(int(i == j)+(-1)**l*int(i == j == 0))
             + Q(4*comb(j, l-i), 2**((j+i)//2))
             for j in range(0, l+1, 2)] for i in range(0, l+1, 2)]


def determinant_coefficients(a):
    # det(tI + a), descending powers, via Newton identities.
    n = len(a)
    powers = a
    e, traces = [Q(1)], [0]
    cols = list(zip(*a))
    for j in range(1, n+1):
        traces.append(sum(row[i] for i, row in enumerate(powers)))
        e.append(sum((-1)**(k-1)*e[j-k]*traces[k] for k in range(1, j+1))/j)
        powers = [[sum(x*y for x, y in zip(row, col)) for col in cols]
                  for row in powers]
    return e


def translate(coeffs, x):
    # Increasing powers in det((t-x)I + a) after zero eigenvalues are removed.
    n = len(coeffs)-1
    return [sum(v*comb(n-j, i)*(-x)**(n-j-i)
                for j, v in enumerate(coeffs[:n-i+1])) for i in range(n+1)]


for l in range(24):
    e = determinant_coefficients(matrix(l))
    c = int(l >= 1)+int(l >= 5 and l % 2 == 1)
    rank = len(e)-1-c
    assert e[rank] > 0 and not any(e[rank+1:])
    q = e[:rank+1]
    shifted = translate(q, Q(2, 3))
    if l == 8:
        assert shifted[0] < 0 and min(shifted[1:]) > 0
        assert min(translate(q, Q(66357, 100000))) > 0
        assert translate(q, Q(66358, 100000))[0] < 0
        print("L=8 reduced polynomial, descending:", " ".join(map(str, q)))
        print("L=8 least positive in (0.66357, 0.66358)")
    else:
        assert min(shifted) > 0
print("Other relative degrees through 23: positive energies > 2/3")
bound = Q(2*comb(24, 5), 3**14)
lower = 1-Q(1, 4)*(1+bound)-Q(1, 32)
assert bound < Q(1, 5) and lower > Q(2, 3)
print(f"Degrees >=24: compression overlap <= {bound}, lower bound {lower}")
