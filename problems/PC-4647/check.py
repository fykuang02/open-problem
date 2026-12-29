"""Graph identities for sticking and slipping contacts."""
from fractions import Fraction as F
from itertools import combinations, product

def rank(rows):
    a = [list(map(F, r)) for r in rows]
    k = 0
    for j in range(len(a[0])):
        p = next((i for i in range(k, len(a)) if a[i][j]), None)
        if p is None:
            continue
        a[k], a[p] = a[p], a[k]
        for i in range(k+1, len(a)):
            f = a[i][j]/a[k][j]
            a[i] = [x-f*y for x,y in zip(a[i], a[k])]
        k += 1
    return k

def bip(n, E):
    seen = {}
    count = 0
    for i in range(n):
        if i in seen:
            continue
        seen[i] = 1
        ok = True
        todo = [i]
        while todo:
            j = todo.pop()
            for a,b in E:
                if j not in (a,b):
                    continue
                k = a+b-j
                if k not in seen:
                    seen[k] = -seen[j]
                    todo.append(k)
                ok &= seen[k] == -seen[j]
        count += int(ok)
    return count

n = 5
edges = list(combinations(range(n),2))
for bits in product([0,1], repeat=len(edges)):
    S = [e for bit,e in zip(bits, edges) if bit]
    B = [[int(i in e) for e in S] for i in range(n)]
    assert n-rank(B) == bip(n,S)
print("graphs tested", 2**len(edges))
# A triangle with two sticking edges 01,12. Slips 02 and 03
# enter this component with weights 2 and 1 respectively.
sign = [1,-1,1,0]
c = [sign[i]+sign[j] for i,j in [(0,2),(0,3)]]
assert sum(i*j for i,j in zip(c,[3,-6])) == 0
print("slip coefficients", c)
# Two trial patches. Internal frustrated edge 02, boundary edge 23.
for u,v in product(range(-6,7), repeat=2):
    x = [u,-u,u,v,-v]
    K = {(0,1):8,(1,2):5,(0,2):1,(2,3):2,(3,4):2}
    q = sum(w*(x[i]+x[j])**2 for (i,j),w in K.items())
    assert q <= 8*u*u+4*v*v
print("quadratic tests", 13**2)
