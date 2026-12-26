from itertools import product
from math import pi, cos, sin

# All independent sets on a 4 x 4 torus. Direction +x gives 16 edges.
V = 16
L = 4


def nxt(i, j):
    return i//L*L + (i+1) % L if j == 0 else (i+L) % V


arcs = [(i, nxt(i, j)) for i in range(V) for j in (0, 1)]
sets = []
for s in range(1 << V):
    if all(not ((s >> a & 1) and (s >> b & 1)) for a, b in arcs):
        bad = sum(1 << a for a in range(V)
                  if not ((s >> a & 1) or (s >> nxt(a, 0) & 1)))
        k = bin(s).count('1')
        assert bin(bad).count('1') == V-2*k
        sets.append((s, k, bad))


for activity in (1, 7, 1024):
    counts = [0]*(1 << V)
    for s, k, bad in sets:
        counts[bad] += activity**k
    for i in range(V):
        for mask in range(1 << V):
            if not (mask >> i & 1):
                counts[mask] += counts[mask | (1 << i)]
    Z = counts[0]
    best = [0]*(V+1)
    for mask, c in enumerate(counts):
        k = bin(mask).count('1')
        best[k] = max(c, best[k])
    # Compare rational roots exactly by powering to a common exponent.
    def dominates(i, j):
        return best[i]**j*Z**i >= best[j]**i*Z**j
    winners = [i for i in range(1, V+1) if all(dominates(i, j) for j in range(1, V+1))]
    assert max(winners) >= V//2
    print('4x4 independent sets', len(sets), 'lambda', activity, 'maximizer sizes', winners)

# Exchange on a large torus, including a defect through the periodic seam.
L = 256
V = L**2
even = {i for i in range(V) if (i//L+i % L) % 2 == 0}
holes = [0, 2+2*L, 234+66*L, 142+200*L, 200+144*L]
assert set(holes) <= even


def vacant_edges(s):
    return {(i, nxt(i, j)) for i in range(V) if i not in s
            for j in (0, 1) if nxt(i, j) not in s}


def defect_phase(s):
    diff = s ^ even
    # The isolated defect stars have primitives supported at their centers.
    assert diff <= set(holes)
    return tuple(int(i in s) ^ ((i//L+i % L) % 2) ^ int(i in diff)
                 for i in range(V))


H = set(holes)
ref = vacant_edges(even-H)
assert len(ref) == 4*len(H)
sumsq = 0
for bits in product((False, True), repeat=len(holes)):
    left = {x for x, b in zip(holes, bits) if b}
    a, b = even-left, even-(H-left)
    assert vacant_edges(a) | vacant_edges(b) == ref and (a ^ b) == H
    assert all(defect_phase(a)) and all(defect_phase(b))
    angles = [2*pi*((i % L)*5+(i//L)*3)/L for i in holes]
    sumsq += sum(sum(f(t)*(1-2*bit) for t, bit in zip(angles, bits))**2 for f in (cos, sin))
average = sumsq/2**len(H)
assert abs(average-len(H)) < 1.e-10
print('256x256 phase-preserving exchanges', 2**len(H), 'mean squared difference', round(average, 9))
