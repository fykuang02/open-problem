"""Standard-library diagnostics for PC-91226. No polymer sampling."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import dist, isclose

a, p = 512, 16
train, shifted = (a + 2) // 2, 6 * p
tolerance = 250
assert train > tolerance and shifted < tolerance / 2
assert Q(p-1, 8) > 1
print("powers of log N: training upper -%d, shifted lower -%d" % (train, shifted))
print("tolerance exponent -%d, ratio exponent +%d" % (tolerance, tolerance//2 - shifted))
print("disjoint-pair entropy margin", Q(p-1, 8)-1)

# Check the normalization, packing and derivative margins without roundoff.
assert 140 * (Q(1,4)-Q(3,5)+Q(3,6)-Q(1,7)) == 1
assert Q(140,64) < 3
w, radius, b = Q(1,100), Q(1,40), Q(1,10**20)
count = 31**3 - 1
assert b * count**3 < 1
assert 28*w + 120*w*w < 1
lo, hi = (1-2*w)/2-radius, Q(1,2)+radius
assert Q(46,100) < lo < hi < Q(53,100)
assert 1-2*w-hi > Q(1,10)
print("inserted length interval", lo, hi, "clearance lower bound", 1-2*w-hi)

# Exhaust the possible collections of small disjoint contour intervals.
N = 400
windows = list(range(40, N//10+1)) + [45, 50]
pool = [(i, i+m) for i in (80, 87, 100, 111, 300, 320)
        for m in (2, 7, 20)]
tested = 0
for intervals in combinations(pool, 3):
    kept = []
    for i,j in sorted(intervals, key=lambda ab: ab[0]-ab[1]):
        if all(j < l or k < i for l,k in kept):
            kept.append((i,j))
        else:
            assert any(l-(k-l) <= i and j <= k+(k-l) for l,k in kept)
    for i,j in kept:
        for s in windows:
            assert 2*sum(k <= i and j <= k+s for k in range(1,N-s+1)) >= s
    tested += 1
print("interval triples checked", tested)

# Differentiate the actual cloud sum on small unscreened-by-neighbors chains.
# Here we remove the common factor b and take w = 0.01.
def smooth(t):
    x = max(0., min(1., t))
    return x**4 * (35 - 84*x + 70*x*x - 20*x**3)


def energy(chain):
    value = 0.
    for i,x in enumerate(chain):
        R = [dist(x,y) for j,y in enumerate(chain) if j != i and dist(x,y) < 1.5]
        for j,k in combinations(range(len(R)), 2):
            u,v = 1-R[j], 1-R[k]
            term = (u*u+v*v)*(1-smooth(100*abs(u)-1))*(1-smooth(100*abs(v)-1))
            for l,r in enumerate(R):
                if l not in (j,k):
                    term *= smooth(5*(r-1.2))
            value += term
    return value


cases = 0
for ds in product((.002,.004,.007), repeat=4):
    chain = [(0.,0.,0.)]
    directions = [(1,0,0), (.96,.28,0), (.8,0,.6), (1,0,0)]
    for d,e in zip(ds,directions):
        chain.append(tuple(x+(1-d)*u for x,u in zip(chain[-1],e)))
    for k in range(3):
        eps = 1e-6
        def moved(delta):
            copy = chain[:]
            copy[2] = tuple(x+(delta if j==k else 0) for j,x in enumerate(chain[2]))
            return energy(copy)
        numeric = (moved(eps)-moved(-eps))/(2*eps)
        exact = 4*(ds[2]*directions[2][k]-ds[1]*directions[1][k])
        assert isclose(numeric, exact, abs_tol=1e-9)
        cases += 1
print("cloud gradient components checked", cases)
print("PASS (diagnostics only)")
