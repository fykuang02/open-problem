"""Local matrix elements and combinatorial tests for the leading ice Hamiltonian."""
from itertools import combinations, product, permutations
from fractions import Fraction as F
from math import pi
from cmath import exp

w = exp(2j*pi/3)
labels = range(4)
rows = [(0, 1, w, w**2), (1, 0, w**2, w),
        (w, w**2, 0, 1), (w**2, w, 1, 0)]
ice = [tuple(1 if i in plus else -1 for i in labels)
       for plus in combinations(labels, 2)]
cases = 0
for a, s, t in product(labels, ice, ice):
    if s[a] != t[a]:
        continue
    amp = sum(rows[a][b]*(s[b]+t[b])/2 for b in labels)
    assert abs(abs(amp)**2-(4 if s == t else 1)) < 1e-12
    count = 0
    for b, c in permutations([i for i in labels if i != a], 2):
        if s[b] == -s[a] and t[c] == -s[a]:
            d, = set(labels)-{a, b, c}
            count += (s[d] != s[a])+(t[d] != t[a])
    assert count == 4*(s != t)
    cases += 1
print('edge environments', cases, 'weighted incidences per wall', 4)

for face in combinations(labels, 3):
    records = []
    for init in ice:
        value = 0
        for order in permutations(combinations(face, 2)):
            state = list(init)
            amp = 1
            for step, (i, j) in enumerate(order):
                if state[i] == state[j]:
                    amp *= 2*(rows[i][j] if state[i] == -1 else rows[i][j].conjugate())
                else:
                    amp *= -1
                state[i] *= -1
                state[j] *= -1
                if step < 2:
                    diff = [u for u in labels if state[u] != init[u]]
                    assert len(diff) == 2
                    amp /= 1 if init[diff[0]] != init[diff[1]] else 3
            assert tuple(state) == init
            value += amp
        records.append(value)
    assert all(abs(z-records[0]) < 1e-12 for z in records)
    print('triangle', face, 'sum at a=1 b=2', format(records[0].real, '.9f'))

# k_i = direction words on the diamond lattice. Sum of signed steps on a
# short loop vanishes iff even and odd positions have equal counts.
loops = []
for path in product(labels, repeat=6):
    if all(path[i-1] != path[i] for i in range(6)) and sorted(path[::2]) == sorted(path[1::2]):
        assert path[:3] == path[3:] and len(set(path)) == 3
        loops.append(path)
assert len(loops) == 24
for bits in product((-1, 1), repeat=6):
    s = [(-1)**i for i in range(6)]
    charge = [(bits[i-1] != s[i])+(bits[i] != s[i]) for i in range(6)]
    assert sum(charge) == 6
print('rooted ring words', len(loops), 'spectator patterns', 64, 'charge', 6)

choices = list(combinations(range(3), 2))
cost = [F(sum(i != j for i, j in product(a, b)), 4) for a, b in product(choices, repeat=2)]
assert max(cost) == F(3, 4)
print('variational wall cost per ring at most', 3 + F(3, 2) + 3*max(cost))
print('threshold bracket in D/|K|', F(4, 27), F(2, 3))
