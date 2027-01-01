"""Integer checks of spin sums, contractions and residual inequalities on small Fock spaces."""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, product, permutations


def need(x):
    if not x:
        raise ArithmeticError('identity mismatch')


# Sparse matrices, indexed by (bra, ket).
def combine(summands):
    out = Counter()
    for weight, m in summands:
        for ij, c in m.items():
            out[ij] += weight*c
    return {ij: c for ij,c in out.items() if c}


def compose(a, b):
    cols = {}
    for (i, j), v in b.items():
        cols.setdefault(i, []).append((j, v))
    out = Counter()
    for (i, k), u in a.items():
        for j, v in cols.get(k, ()):
            out[i,j] += u*v
    return {ij:c for ij,c in out.items() if c}


def adj(a):
    return {(j,i):c for (i,j),c in a.items()}


@lru_cache(maxsize=2048)
def W(n, edges):
    out = Counter()
    for spins in product(range(2), repeat=len(edges)):
        modes = [(2*a + s, 2*b + s) for (a,b),s in zip(edges, spins)]
        if any(len({v[k] for v in modes}) < len(edges) for k in (0,1)):
            continue
        for j in range(4**n):
            i = j
            phase = 1
            for k,seq in ((1,modes), (0,modes[::-1])):
                for pair in seq:
                    bit = 1 << pair[k]
                    if bool(i & bit) != bool(k):
                        phase = 0
                        break
                    if (i & (bit - 1)).bit_count() % 2:
                        phase = -phase
                    i ^= bit
            if phase:
                out[i,j] += phase
    return {ij:c for ij,c in out.items() if c}


@lru_cache(maxsize=1024)
def odd(n, y, L, s):
    bit = 1 << (2*y+s)
    c = {(j ^ bit,j):(-1)**((j & (bit-1)).bit_count()) for j in range(4**n) if j & bit}
    return compose(W(n, L), c)


def matches(a, b):
    # Enumerate position-labelled matchings, including equal sites.
    choices = [(-1,) + tuple(j for j,v in enumerate(b) if v==u) for u in a]
    for seq in product(*choices):
        js = [j for j in seq if j>=0]
        if len(js)==len(set(js)):
            yield seq


def p0(y, L, z, M):
    for seq in matches([u for u,v in L], [p for p,q in M]):
        edges = [(y,z)] + [(v,u if j<0 else M[j][1]) for (u,v),j in zip(L,seq)]
        edges.extend((p,q) for j,(p,q) in enumerate(M) if j not in seq)
        yield 1, tuple(sorted(edges))


def p1(y, L, z, M):
    for seq in matches([v for u,v in L]+[y], [q for p,q in M]+[z]):
        edges = [(u,v if j<0 else M[j][0]) for (u,v),j in zip(L,seq) if j!=len(M)]
        edges.extend((q,p) for j,(p,q) in enumerate(M) if j not in seq)
        if seq[-1]==len(M):
            yield 2,tuple(sorted(edges))
        else:
            a = z if len(M) not in seq else L[seq.index(len(M))][0]
            b = y if seq[-1]<0 else M[seq[-1]][0]
            yield -1,tuple(sorted(edges+[(a,b)]))


def all_ops(n,d):
    return [(i,v) for i in range(n) for k in range(d+1)
            for v in combinations_with_replacement(product(range(n),repeat=2), k)]


def products(n, k, h):
    count = 0
    for (y,L),(z,M) in product(all_ops(n,k), all_ops(n,h)):
        pairs = [(odd(n,y,L,s),odd(n,z,M,s)) for s in (0,1)]
        direct0 = combine((1,compose(adj(a),b)) for a,b in pairs)
        direct1 = combine((1,compose(a,adj(b))) for a,b in pairs)
        need(combine((d,W(n,E)) for d,E in p0(y,L,z,M))==direct0)
        need(combine((d,W(n,E)) for d,E in p1(y,L,z,M))==direct1)
        count += 1
    print(n,'sites',count,'ordered pairs times two contractions on',4**n,'basis states')


def six():
    count = 0
    for u in combinations_with_replacement(range(3),3):
        for v in combinations_with_replacement(range(3),3):
            need(combine((1,W(3,tuple(sorted(zip(u,p))))) for p in permutations(v))=={})
            count += 1
    print(count,'six-term identities, with repetitions')


def residual():
    count = 0
    for n in range(1,6):
        for m in product((1,2),repeat=n):
            if sum(m)>5:
                continue
            for z in product((0,1,2),repeat=n):
                a = 1
                for k,x in zip(m,z):
                    a *= x if k==1 else x*(x-1)
                if 2 in m:
                    for i,k in enumerate(m):
                        if k==2:
                            need(a<=2**n * (z[i]==2))
                else:
                    need(a<=1+sum(2**i * (x==2) for i,x in enumerate(z)))
                count += 1
    for u,v in ((4,4),(16,1),(8,2)):
        need(4*u*v==8**2)
    print(count,'diagonal mass inequalities, all multiplicities through five arrows')


if __name__ == '__main__':
    products(2,2,2)
    products(3,2,1)
    six()
    residual()
