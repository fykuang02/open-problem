"""Exact accounting tests for translations, independent filling and replication."""
from fractions import Fraction as F
from itertools import product
from collections import Counter


def kernel(i, j):
    # A strictly positive definite surrogate on a finite line.
    return F(1, 2**abs(i-j))


def D(a, b):
    return sum(x*y*kernel(i, j) for i, x in a.items() for j, y in b.items())


def plus(a, b, sign=1):
    c = Counter(a)
    for key, val in b.items():
        c[key] += sign*val
    return c


def shift(a, j):
    return {i+j: v for i, v in a.items()}


def pair(points):
    return sum(kernel(x, y) for i, x in enumerate(points) for y in points[:i])


original = [0, 3, 37]  # One remote point.
old = Counter(original)
bg = Counter(range(1, 4))
box = Counter(range(5))
law = [(-1, F(1, 4)), (0, F(1, 2)), (1, F(1, 4))]
jel = pair(original)-D(old, bg)+D(bg, bg)/2
mean = Counter()
avg_pairs = shell_saving = 0
for t, prob in law:
    shell = sorted(set(box)-set(shift(bg, t)))
    m = len(shell)
    mass = Counter(shell)
    shell_saving += prob*D(mass, mass)/(2*m)
    for fill in product(shell, repeat=m):
        sample = [x+t for x in original] + list(fill)
        for i in sample:
            mean[i] += prob/m**m
        avg_pairs += prob*pair(sample)/m**m
defect = plus(mean, box, -1)
indirect = avg_pairs - D(mean, mean)/2
assert indirect == jel - D(defect, defect)/2 - shell_saving
assert indirect <= jel
print('shifted-shell identity: exact, with a remote point')
# Independent copies have cancelling cross terms including overlap of mean supports.
for j in (5, 35, 40):
    other = shift(mean, j)
    union = plus(mean, other)
    assert 2*avg_pairs+D(mean, other)-D(union, union)/2 == 2*indirect
print('independent product additivity: exact, including overlaps')
for s in (F(1, 4), F(3, 4), F(1), F(3, 2), F(5, 2)):
    theta = (3-s)/(14-s)
    power = F(3, 2) - (1-theta)*(3-s/2)
    assert power == -4*theta
    print('s =', s, ' density error power =', power, ' loss power =', power+3*theta)
