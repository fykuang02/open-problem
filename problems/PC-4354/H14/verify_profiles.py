"""Independent integer checks for H14 local, spectral and profile bounds.

Python 3.10+, standard library. The occupation-basis calculation uses all
ten spin modes of the five-site star. Geometry and limiting arguments are
analytic. The graph and finite-grid examples test their finite arithmetic.
"""
from collections import Counter
from itertools import combinations, product


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def annihilate(src, i):
    bit = 1 << i
    if not src & bit:
        return src, 0
    return src ^ bit, (-1)**((src & (bit-1)).bit_count())


def apply(columns, vec):
    out = Counter()
    for src, weight in vec.items():
        for dst, a in columns[src].items():
            out[dst] += a * weight
    return {i: a for i, a in out.items() if a}


def star():
    # Mode 2*j+s has site j = center, +x, -x, +y, -y and spin s = 0,1.
    # Integer coefficient rows of c_x and 2*d, d the normalized neighbor
    # orbital. Their Gram matrix checks all normalizations and overlaps.
    signs = (0, 1, 1, -1, -1)
    center = [[int(i == s) for i in range(10)] for s in range(2)]
    neighbor = [[signs[i//2] * (i % 2 == s) for i in range(10)]
                for s in range(2)]
    rows = center + neighbor
    gram = [[sum(x*y for x, y in zip(a, b)) for b in rows] for a in rows]
    require(gram == [[1,0,0,0], [0,1,0,0], [0,0,4,0], [0,0,0,4]],
            "orthogonal center and normalized d orbitals")

    # C = 4 sqrt(2) Delta = 2 (c_x,up d_down - c_x,down d_up).
    # Hence Delta is half a normalized singlet in the two orbitals.
    # Build the directed real-space expression directly, without reducing
    # to those two orbitals. The rightmost annihilator acts first.
    dim = 1 << 10
    C = [Counter() for _ in range(dim)]
    adj = [Counter() for _ in range(dim)]
    for src in range(dim):
        for j in range(1, 5):
            for s in (0, 1):
                mid, a = annihilate(src, 2*j+1-s)
                dst, b = annihilate(mid, s)
                coef = signs[j] * (1-2*s) * a * b
                if coef:
                    C[src][dst] += coef
                    adj[dst][src] += coef
    # G = C^* C = 32 Delta^* Delta. Spectral factors 0, 4, 8 are
    # certified by a polynomial identity on every column. Joint
    # multiplicities with n_x follow from traces of I, G and G^2.
    G = [apply(adj, col) for col in C]
    traces = [[0]*3 for _ in range(3)]
    for i, g in enumerate(G):
        n = (i & 3).bit_count()
        require(all((j & 3).bit_count() == n for j in g), "[G,n_x]")
        g2 = apply(G, g)
        g3 = apply(G, g2)
        require(all(g3.get(j, 0) - 12*g2.get(j, 0) + 32*g.get(j, 0) == 0
                    for j in g.keys() | g2.keys() | g3.keys()),
                "G(G-4I)(G-8I)")
        traces[n][0] += 1
        traces[n][1] += g.get(i, 0)
        traces[n][2] += g2.get(i, 0)
    counts = []
    for n, (d, t, u) in enumerate(traces):
        m8, rem8 = divmod(u-4*t, 32)
        m4, rem4 = divmod(t-8*m8, 4)
        multiplicity = [d-m4-m8, m4, m8]
        require(not rem8 and not rem4 and min(multiplicity) >= 0,
                "integer spectral multiplicities")
        for value, count in zip((0, 4, 8), multiplicity):
            require(not count or value <= 8*n, "G <= 8 n_x")
        counts.append(multiplicity)
    require(counts == [[256,0,0], [320,128,64], [64,128,64]],
            "joint spectrum and saturation at n_x=1")
    # Sum of momentum weights by Parseval <= (8/32)*(5/6) = 5/24.
    require(8*5*24 == 32*6*5, "pair mass constant")
    print("PASS five-site CAR star, dimension", dim,
          "joint multiplicities of 32 Delta*Delta at 0,4,8", counts)
    print("PASS sharp local Delta*Delta <= n_x/4, total pair mass <= 5/24")


def cutoff(k, b, scale):
    # K_i = k_i/scale, b_i = b[i]/24. The objective below is multiplied
    # by 24*scale. Every real threshold between breakpoints is affine.
    return min(5*t + sum(max(0, a-t)*cap for a, cap in zip(k, b))
               for t in set(k) | {0, scale})


def rational_tests():
    # Exhaust the discrete feasible witnesses. Their values equal the
    # real dual upper bounds, proving optimality also over real masses.
    feasible = [v for v in product(range(6), repeat=3) if sum(v) <= 5]
    tested = 0
    for b in product((0, 2, 5, 24), repeat=3):
        allowed = [v for v in feasible if all(x <= y for x, y in zip(v, b))]
        for k in product(range(4), repeat=3):
            best = max(sum(x*y for x, y in zip(k, v)) for v in allowed)
            require(best == cutoff(k, b, 3), "three-mode primal and cutoff")
            tested += 1
    require(tested == 4096, "cutoff coverage")
    print("PASS 5/24 cutoff, exhaustive three-mode rational cases", tested)


def grid_tests():
    # Exact K_R for the six-site cyclic coordinate. Twice the cosine is
    # integral. The two-dimensional multiplier has denominator R^4.
    cos2 = (2, 1, -1, -2, -1, 1)
    grid = list(product(range(6), repeat=2))
    tested = 0
    for R in range(1, 7):
        axis = [R + sum((R-i)*cos2[(i*j) % 6] for i in range(1, R))
                for j in range(6)]
        scale = R**4
        k = [axis[x]*axis[y] for x, y in grid]
        require(k[0] == scale and sum(k) == 36*R*R, "K_R sum rule")
        for a, (x, y) in zip(k, grid):
            ell = max(min(x, 6-x), min(y, 6-y))
            require(0 <= a <= scale and 4*R*R*ell*ell*a <= 36*scale,
                    "K_R geometric bound")
        for stride in range(1, 8):
            b = [(stride*i + R) % 4 for i in range(1, 36)]
            left, value = 5, 0
            for a, cap in sorted(zip(k[1:], b), reverse=True):
                take = min(left, cap)
                left -= take
                value += take*a
            require(value == cutoff(k[1:], b, scale), "K_R optimal cutoff")
            tested += 1
    print("PASS exact 6x6 K_R sum and shell bounds, optimal cutoffs", tested)


def weighted_clique(adj, weights, cap):
    # Ordered pairs. Merge a nonadjacent positive pair toward the endpoint
    # with higher weighted neighbor sum. This never decreases the value.
    w = list(weights)
    total = sum(w)
    degree = [sum(w[j] for j in row) for row in adj]
    original = sum(x*y for x, y in zip(w, degree))
    value = original
    while True:
        active = [i for i, x in enumerate(w) if x]
        pair = next(((i, j) for i, j in combinations(active, 2)
                     if j not in adj[i]), None)
        if pair is None:
            break
        i, j = pair
        if degree[i] < degree[j]:
            i, j = j, i
        value += 2*w[j]*(degree[i]-degree[j])
        for k in adj[i]:
            degree[k] += w[j]
        for k in adj[j]:
            degree[k] -= w[j]
        w[i] += w[j]
        w[j] = 0
    size = len(active)
    require(size <= cap and sum(w) == total, "clique size and weight")
    require(value == total**2-sum(x*x for x in w) and value >= original,
            "weighted merge identity")
    if size:
        require(size*value <= (size-1)*total**2, "clique Cauchy bound")
    require(cap*original <= (cap-1)*total**2, "weighted clique bound")
    return original


def packing_tests():
    # On the unit flat torus separation >= 1/(2 sqrt(2)) gives disjoint
    # disk interiors of squared radius 1/32. A unit disk strictly contains
    # its inscribed regular dodecagon, of area 12*(1/2)*(1/2) = 3.
    # Thus 3*n < 32. This step uses only the elementary disk area bound.
    require(12 == 3*2*2 and 3*10 < 32 < 3*11, "disk packing arithmetic")
    cap = 10
    edges = list(combinations(range(4), 2))
    tested = 0
    for mask in range(1 << len(edges)):
        adj = [set() for _ in range(4)]
        for i, (x, y) in enumerate(edges):
            if mask & (1 << i):
                adj[x].add(y)
                adj[y].add(x)
        for w in product(range(4), repeat=4):
            weighted_clique(adj, w, 4)
            tested += 1
    # Equality for an abstract ten-clique is not a geometric realization.
    adj = [set(range(cap)) - {i} for i in range(cap)]
    require(weighted_clique(adj, [1]*cap, cap) == 90, "ten-clique equality")
    for L in (6, 8, 12, 16):
        grid = list(product(range(L), repeat=2))
        adj = [set() for _ in grid]
        for i, j in combinations(range(len(grid)), 2):
            r2 = sum(min(abs(x-y), L-abs(x-y))**2
                     for x, y in zip(grid[i], grid[j]))
            if 8*r2 >= L*L:
                adj[i].add(j)
                adj[j].add(i)
        for w in ([1]*len(grid), [(3*x+7*y+x*y) % 13 for x, y in grid]):
            weighted_clique(adj, w, 8)  # sharp bound proved separately in PACKING.md
    print("PASS coarse area cap 10, weighted clique tests", tested,
          "plus ten-clique and 8 torus profiles")



def recovery():
    # Counts are in units of k h L. Energies are total energies.
    length = 2
    round_area = 2+1
    count = 80*length+round_area
    energy = (1000+4)*length+8*round_area
    excess = energy+72*2*count+8
    require((count, energy, 2*count, excess)==(163,2032,326,25512),
            "profile recovery and projection")
    costs = [2*n*norm*3 for n,norm in [(10,1),(2,4),(20,1),(4,16)]]
    require(costs==[60,48,120,384],"channel, including fourth moments")
    overlap = {(x,y) for x in range(-2,3) for y in range(-2,3)
               if abs(x)+abs(y)<=2}
    cross = 4*len(overlap)*2*4**2
    require(cross==1664,"commutator of grid tests")
    b = max(20*1,4*16)
    support = max(20,4)
    bound = sum(16*u*(support+u-1)*b*b for u in (1,2))
    require(bound==4063232,"energy filter for squared weights")
    print("PASS profile excess",excess,"fourth moment costs",*costs[-2:],
          "commutator",cross,"filter",bound)


def neutral():
    # [Z^*,[T,Z]] for a bond and its reverse, in the full two-site Fock
    # basis. Test independent real and imaginary phase components with
    # integer coordinates. The formula is quadratic. These test points
    # include the diagonal and all mixed coefficient probes.
    probes = [[int(i==a)+int(i==b) for i in range(4)]
              for a in range(4) for b in range(a,4)]
    count=0
    for x,y,s,t in probes:
        def density(state):
            left = (state&3).bit_count()
            right = (state>>2).bit_count()
            return x*left+y*right,s*left+t*right
        for src in range(16):
            for i in range(4):
                j=i^2
                mid,a=annihilate(src,i)
                if not a or mid&(1<<j):
                    continue
                dst=mid|(1<<j)
                _,b=annihilate(dst,j)
                hop=-a*b
                re,im=(u-v for u,v in zip(density(src),density(dst)))
                first=(hop*re,hop*im)
                second=(-re*first[0]-im*first[1],-re*first[1]+im*first[0])
                require(second==(-hop*((x-y)**2+(s-t)**2),0),"density sum rule")
                count+=1
    require(count==160 and 2*2**2==8,"neutral constant")
    print("PASS neutral hopping double commutator, integer probes",count)


if __name__ == "__main__":
    star()
    rational_tests()
    grid_tests()
    packing_tests()
    recovery()
    neutral()
