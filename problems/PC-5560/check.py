"""Direct binary cellular checks, independent of splitting-field arithmetic."""
from itertools import product

def rank(rows):
    pivots = {}
    for v in rows:
        while v:
            b = v.bit_length()
            if b not in pivots:
                pivots[b] = v
                break
            v ^= pivots[b]
    return len(pivots)

def audit(s):
    L = 2**s - 1
    sites = list(product(range(L), repeat=3))
    o, x, y, z = (0,0,0), (1,0,0), (0,1,0), (0,0,1)
    add = lambda a,b: tuple((u+v) % L for u,v in zip(a,b))
    scale = lambda a,t: tuple(u*t % L for u in a)
    F = [[(o,x),(y,)],[(z,),(o,z)]]
    G = [[(o,y),(x,)],[(z,),(o,z)]]
    def adj(M):
        return [[M[1][1],M[0][1]],[M[1][0],M[0][0]]]
    def det(M):
        p = set()
        for i in range(2):
            for a,b in product(M[0][i],M[1][1-i]):
                p ^= {add(a,b)}
        return sorted(p)

    def index(v,i,j):
        return 4*((v[0]*L+v[1])*L+v[2])+2*i+j
    m = 4*L**3
    d1 = [0]*(2*m)
    d2 = []
    for v,i,j in product(sites,range(2),range(2)):
        k = index(v,i,j)
        col = 0
        for t in range(2):
            for a in F[t][i]:
                b = index(add(v,a),t,j)
                d1[k] ^= 1 << b
                col ^= 1 << (b+m)
            for a in G[t][j]:
                b = index(add(v,a),i,t)
                d1[k+m] ^= 1 << b
                col ^= 1 << b
        d2.append(col)
    def syn(vec):
        syndrome = 0
        while vec:
            bit = vec & -vec
            syndrome ^= d1[bit.bit_length()-1]
            vec ^= bit
        return syndrome

    assert not any(map(syn,d2))
    k = 2*m-rank(d1)-rank(d2)
    assert k == 2*(L-1)
    generators = []
    for block,M in enumerate([F,G]):
        fac = det(M)
        def path(v,i,j,depth):
            if depth:
                for a in fac:
                    yield from path(add(v,scale(a,2**(depth-1))),i,j,depth-1)
            else:
                for t in range(2):
                    for a in adj(M)[t][j if block else i]:
                        ui,uj = (i,t) if block else (t,j)
                        yield block*m + index(add(v,a),ui,uj)
        for i,j in product(range(2), repeat=2):
            vec = sy = peak = 0
            for depth in (0,s):
                for b in path(o,i,j,depth):
                    vec ^= 1 << b
                    sy ^= d1[b]
                    peak = max(peak,sy.bit_count())
            assert sy == 0
            if block == 0 and i == j == 0:
                first_peak = peak
                assert rank(d2+[vec]) > rank(d2)
            pattern = [(v,t,u) for v,t,u in product(sites,range(2),range(2))
                       if vec >> (block*m+index(v,t,u)) & 1]
            for a in sites:
                generators.append(sum(1 << (block*m+index(add(a,v),t,u)) for v,t,u in pattern))
    assert not any(map(syn,generators))
    dim = rank(d2+generators)-rank(d2)
    assert k == dim
    print("L",L,"encoded",k,"phase span",dim,"first path peak",first_peak)

for s in [2,3]:
    audit(s)
