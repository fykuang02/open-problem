from collections import defaultdict
from itertools import permutations

def bond(d):
    return {(a,)+(0,)*(d-1)+(a,): 1 for a in (1,2,3)}

def chir(a, b):
    terms = {}
    for i,j,k in permutations((1,2,3)):
        sign = 1 if (j-i) % 3 == 1 else -1
        terms[(i,)+(0,)*(a-1)+(j,)+(0,)*(b-1)+(k,)] = sign
    return terms

def plus(*xs):
    out = defaultdict(int)
    for a,x in xs:
        for w,c in x.items():
            out[w] += a*c
    return {k:v for k,v in out.items() if v}

def comm(x, y):
    """Translation sum of [x,y]/(2i)."""
    out = defaultdict(int)
    for u,a in x.items():
        for v,b in y.items():
            for s in range(1-len(v), len(u)):
                w = [0]*(-min(0,s)) + list(u) + [0]*max(0, s+len(v)-len(u))
                p = 0
                for j,r in enumerate(v, max(s,0)):
                    l = w[j]
                    if r and l and l != r:
                        p += 1 if (r-l)%3 == 1 else -1
                    w[j] ^= r
                if p % 2 == 0:
                    continue
                while w[0] == 0:
                    w.pop(0)
                while w[-1] == 0:
                    w.pop()
                out[tuple(w)] += a*b*(1 if p%4 == 1 else -1)
    return {k:v for k,v in out.items() if v}

u,v,w = map(bond, (1,2,3))
q = chir(1,1)
p = plus((1,chir(1,2)),(1,chir(2,1)))

z = plus((1,p),(1,chir(1,3)),(1,chir(2,2)),(1,chir(3,1)))
relations = [
    comm(u,q),
    plus((1,comm(v,q)),(1,comm(u,p))),
    plus((1,comm(v,p)),(1,comm(w,q)),(1,comm(u,z))),
]
for i, result in enumerate(relations):
    print("Order", i, "uncancelled Pauli orbits", len(result))
    assert not result
print("Orbits of [V, P]/(2i) in Pauli normalization:", len(comm(v,p)))
print("Squared trimer chirality norm (spin normalization):", sum(a*a for a in q.values()), "/ 64")
assert len(comm(v,p)) == 48 and sum(a*a for a in q.values()) == 6
print("PASS")
