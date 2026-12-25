"""Exact absorption probabilities for three sites. No external packages."""
from fractions import Fraction as R
from itertools import combinations, product
from math import log

n = 3
V = tuple(range(n))
bits = tuple(product((0,1),repeat=n))


def subsets(v):
    for m in range(len(v)+1):
        yield from combinations(v,m)


def sample(q, window):
    # State entries: -1 asleep, 0 empty, positive active counts.
    # Always move the leftmost active site.
    start = (1,)*n
    states = [start]
    index = {start: 0}
    rows = []
    for s in states:
        i = next(k for k in V if s[k] > 0)
        a = R(1) if s[i]>1 or i in window else q
        choices = []
        v=list(s)
        v[i] = -1
        choices.append((tuple(v), 1-a))
        for j in (i-1,i+1):
            v=list(s)
            v[i] -= 1
            if j in V:
                v[j] = abs(v[j])+1
            choices.append((tuple(v), a/2))
        rows.append({})
        for t,r in choices:
            if not r:
                continue
            if max(t)>0 and t not in index:
                index[t]=len(states)
                states.append(t)
            rows[-1][t]=rows[-1].get(t,0)+r
    m=len(states)
    # Solve (I-Q)X=R by rational elimination.
    mat=[[R(i==j) for j in range(m)] + [R(0)]*len(bits)
         for i in range(m)]
    for i,row in enumerate(rows):
        for t,r in row.items():
            if max(t)>0:
                mat[i][index[t]]-=r
            else:
                mat[i][m+bits.index(tuple(-x for x in t))]+=r
    for i in range(m):
        a=mat[i][i]
        mat[i]=[x/a for x in mat[i]]
        for j in range(m):
            if j==i or not mat[j][i]:
                continue
            a=mat[j][i]
            mat[j]=[x-a*y for x,y in zip(mat[j],mat[i])]
    law=dict(zip(bits,mat[0][m:]))
    assert min(law.values()) >= 0 and sum(law.values()) == 1
    return law


def green(i,j):
    return R(2*(min(i,j)+1)*(n-max(i,j)),n+1)


for q in (R(1,2),R(2,3)):
    p=1-q
    pi=sample(q,())
    events=0
    for W in subsets(V):
        if not W:
            continue
        nu=sample(q,W)
        B=sum(green(i,j) for i in W for j in W)
        outside=tuple(i for i in V if i not in W)
        for A in subsets(tuple(product((0,1),repeat=len(outside)))):
            if not A:
                continue
            states=[s for s in bits if tuple(s[i] for i in outside) in A]
            t=sum(nu[s] for s in states)
            holes=sum(pi[s] for s in states if all(not s[i] for i in W))
            assert 0 < holes <= q**len(W)*t
            assert log(holes/t) >= float(B/t)*log(q)-1e-12
            for S in subsets(W):
                prob=sum(pi[s] for s in states
                         if all(s[i]==(i in S) for i in W))
                assert prob >= p**len(S)*holes
            events+=1
    print("q",q,"nonempty exterior events",events)
    print("one-hole probabilities",*(str(sum(pi[s] for s in bits if not s[i]))
                                       for i in V))
    print("both end sites vacant",pi[(0,0,0)]+pi[(0,1,0)])
