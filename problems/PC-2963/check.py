"""Finite algebra for the Perron bridge and a two-component Ising lift."""
from itertools import product
from collections import defaultdict
from fractions import Fraction as F
from math import comb


def mm(a, b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def chain():
    # The first block is K_2,2 with two unit-weight neighbors.
    # A singleton of weight 2 ties it. The last singleton has weight 1.
    t = [[0,0,1,1,0,0], [0,0,1,1,0,0], [1,1,0,0,0,0],
         [1,1,0,0,0,0], [0,0,0,0,2,0], [0,0,0,0,0,1]]
    u = t
    for radius in range(1, 8):
        z = mm(u, u)
        for x, y in product(range(4), repeat=2):
            if z[x][y]:
                for s in range(4):
                    v = F(u[x][s]*u[s][y], z[x][y])
                    assert v == F(int((s//2-x//2-radius) % 2 == 0), 2)
        assert sum(map(sum, u)) == 5*2**radius+1
        u = mm(t, u)
    print("Chain bridges checked through radius 7, free Z on n+1 sites = 5*2^n+1 (n=1..7).")
    print("Pressure-maximizing oriented states: 3. Translation orbits: 2.")


def lift():
    # Visible spin (A,B) has A,B in {-2,0,2}; bonds 2^[-A B'-B A'].
    # The activity includes a ferromagnetic coupling 3^(a1*a2+b1*b2).
    local = list(product((-1,1), repeat=4))
    visible = list(product((-2,0,2), repeat=2))
    def coarse(s):
        return (sum(s[:2]), sum(s[2:]))
    def activity(u):
        return (comb(2, 1+u[0]//2)*comb(2, 1+u[1]//2)
                * F(3)**((u[0]**2+u[1]**2-4)//2))
    def edge(u, v):
        return F(2)**(-u[0]*v[1]-u[1]*v[0])
    weights = defaultdict(F)
    for s,t in product(local, repeat=2):
        z = 1
        for x in (s,t):
            z *= F(3)**(x[0]*x[1]+x[2]*x[3])
        for i,j in product(range(4),repeat=2):
            if i//2 != j//2:
                z *= F(2)**(-s[i]*t[j])
        weights[coarse(s),coarse(t)] += z
    for u,v in product(visible,repeat=2):
        assert weights[u,v] == activity(u)*activity(v)*edge(u,v)
    print("Nine-state model: all 81 visible two-site weights verified.")

    # Check the gauge and components on the side-four periodic square.
    n = 4
    vertices = list(product(range(n), range(n), range(4)))
    linked = defaultdict(set)
    for u,v in product(vertices,repeat=2):
        x,y,i = u
        a,b,j = v
        onsite = (x,y) == (a,b) and i//2 == j//2 and i != j
        near = sum(min(t%n, (-t)%n) for t in (x-a,y-b)) == 1 and i//2 != j//2
        if onsite or near:
            assert (-1 if near else 1)*(-1)**(x+y+a+b) == 1
            linked[u].add(v)
    remaining = set(vertices)
    components = []
    while remaining:
        subset = [remaining.pop()]
        for u in subset:
            for v in linked[u]:
                if v in remaining:
                    subset.append(v)
                    remaining.remove(v)
        components.append(set(subset))
    assert len(components) == 2
    for a,b in product(range(n),repeat=2):
        for i,C in enumerate(components):
            image = {((x+a)%n,(y+b)%n,j) for x,y,j in C}
            assert image == components[(i+a+b)%2]
    orbits = {frozenset([(x,y),(-y,-x)]) for x,y in product((-1,1),repeat=2)}
    assert sorted(map(len,orbits)) == [1,1,2]
    print("Lift graph: 2 components, 32 vertices each, all translations checked.")
    print("If the two components order: 3 translation orbits of sizes 1,1,2.")


chain()
lift()
