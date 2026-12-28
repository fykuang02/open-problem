"""PC-91111. Generate integer potentials with Numba, replay with Python ints.
Run with Python 3, NumPy and Numba. No external tables are used.
"""
from fractions import Fraction
from itertools import product
import numpy as np
from numba import njit

B = 10**6
STEPS = 640
# Indices in the paper, sorted coordinates, lower left corner for square.
cases = [
    (1, ((0,0),(0,1),(0,3)), None),
    (2, ((0,0),(0,1),(1,0)), (-1,-1)),
    (3, ((0,0),(0,1),(1,2)), (-1,0)),
    (4, ((0,0),(0,1),(2,0)), None),
    (5, ((0,0),(0,2),(0,4)), None),
    (6, ((0,0),(0,2),(1,1)), None),
    (8, ((0,0),(0,2),(2,0)), (-1,-1)),
    (9, ((0,0),(0,2),(2,1)), (-1,-1)),
    (11, ((0,0),(1,1),(2,2)), (-1,-1)),
    (12, ((0,0),(1,2),(2,1)), (0,0)),
]

def norm(P):
    a, b = min(x for x,y in P), min(y for x,y in P)
    return tuple(sorted((x-a,y-b) for x,y in P))

def orbit(P):
    return {norm([(a*x,b*y) if h else (a*y,b*x) for x,y in P])
            for a,b,h in product([1,-1],[1,-1],[0,1])}

def block(A, origin):
    if origin is not None:
        x,y = origin
        return list(product(range(x,x+4),range(y,y+4)))
    X = range(max(x for x,y in A)+1)
    Y = range(max(y for x,y in A)+1)
    return [(x,y) for x in range(-1,X.stop+1) for y in range(-1,Y.stop+1)
            if x in X or y in Y]

@njit
def generate(types, edges):
    n = len(types)
    m = 1 << (n-1)
    code = np.zeros((m,n),np.int8)
    for z in range(m):
        for i in range(n):
            free = 4
            bad = 0
            for j in range(n):
                if edges[i,j]:
                    free -= 1
                    bad += int((((z>>i)^(z>>j))&1)==(types[i]>0))
            lo = 2*bad-4
            hi = lo+2*free
            # Negative only, negative or zero, zero only, all signs,
            # zero or positive, positive only.
            if hi < 0: kind = -1
            elif hi == 0: kind = 0 if lo < 0 else 1
            elif lo < 0: kind = 3
            elif lo == 0: kind = 4
            else: kind = 4+lo
            code[z,i] = kind
    a = np.zeros(m,np.int64)
    b = a.copy()
    for _ in range(STEPS):
        for z in range(m):
            score = 0
            for i in range(n):
                c = code[z,i]
                y = z^(1<<i)
                if y >= m: y = 2*m-1-y
                d = b[y]-b[z]
                w = B*(2-types[i])
                if c == 0: score += min(d,0)
                if c == 1: score += d
                if c == 3: score += min(0,d,2*d+2*w)
                if c == 4: score += min(d,2*d+2*w)
                if c >= 6: score += 2*d+(c-4)*w
            a[z] = b[z]+score//(2*n)
        a,b = b,a
    return b

def replay(A, S, table):
    # Recompute each inequality directly by exterior spin sums.
    n = len(S)
    near = [[j for j,(r,t) in enumerate(S) if abs(r-x)+abs(t-y)==1]
            for x,y in S]
    tau = [-1 if u in A else 1 for u in S]
    V = table.tolist()
    V.extend(V[::-1])
    low = 10**40
    for z in range(1 << (n-1)):
        s = [1-2*((z>>i)&1) for i in range(n)]
        score = 0
        for i,J in enumerate(near):
            d = V[z^(1<<i)]-V[z]
            field = sum(s[j] for j in J)
            possible = [-tau[i]*s[i]*(field+v)
                        for v in range(len(J)-4,5-len(J),2)]
            score += min(0 if g<0 else d if g==0 else
                         2*d+B*(2-tau[i])*g for g in possible)
        low = min(score,low)
    return low

used = set()
total = 0
print('row orbit sites min_score')
for row,A,origin in cases:
    O = orbit(A)
    assert not used.intersection(O)
    used.update(O)
    for shape in O:
        for x,y in shape:
            for u,v in shape:
                if abs(x-u)==abs(y-v)==1:
                    assert all(-1<=i-min(x,u)<=2 and -1<=j-min(y,v)<=2
                               for i,j in shape)
    S = block(A,origin)
    assert set(A)<=set(S) and len(S)==len(set(S))
    assert all(max(abs(x-i),abs(y-j))<=5 for x,y in A for i,j in S)
    edges = np.array([[abs(x-u)+abs(y-v)==1 for x,y in S] for u,v in S])
    types = np.array([-1 if t in A else 1 for t in S],np.int64)
    score = replay(A,S,generate(types,edges))
    assert score>0
    print(row,len(O),len(S),score,flush=True)
    total += score*len(O)
C = Fraction(total,2*B)
print('triple coefficient',C)
print('cubic lower bound',C-28*Fraction(144,209))
assert C>20
