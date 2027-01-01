"""Checks for the two-copy window. No CPMC simulation."""
from itertools import combinations
import numpy as np

def sectors(n, q):
    return [sum(1 << i for i in a) for a in combinations(range(n), q)]

def hop(x, i, j):
    if (x >> i ^ x >> j) & 1:
        a, b = sorted([i, j])
        parity = (x >> (a+1) & ((1 << (b-a-1))-1)).bit_count()
        return x ^ (1 << i) ^ (1 << j), (-1)**parity
    return x, 0

# Spinful four-cycle at U=0, chemical potential zero.
# q=2 and q=6 are both minimizing. Check the coherent double commutator.
def block(q):
    states = sectors(8, q)
    idx = {x:i for i,x in enumerate(states)}
    H = np.zeros((len(idx), len(idx)))
    for x in states:
        for j in range(8):
            y, sign = hop(x, j, (j+2)%8)
            H[idx[y],idx[x]] -= sign
    e,u = np.linalg.eigh(H)
    assert abs(e[0]+4)<1e-12
    return states,H,u[:,0]

s,A,u = block(2)
t,B,v = block(6)
w = np.kron(u,v)
D = np.kron(A,np.eye(len(t)))+np.kron(np.eye(len(s)), B)
assert np.linalg.norm(D@w+8*w)<1e-11
weight = np.zeros(len(w))
num = den = 0.
for h in range(5):
    mask = (1 << (2*h))-1
    Y = np.array([(a & ~mask).bit_count()+(b & mask).bit_count()
                  for a in s for b in t])
    F = np.maximum(0., 1-np.abs(Y-4)/2)
    weight += F**2
    z = F*w
    cost = z @ (D@z+8*z)
    dc = -.5*w@((F[:,None]-F[None,:])**2*D)@w
    assert abs(cost-dc)<1e-12 and cost>=-1e-12
    num += cost
    den += z@z
assert min(weight)>=.25 and num>0
print("coherent charge-window test passed, summed cost/weight",round(num/den,8))
for L in range(3,21):
    edges = [((x,y),((x+i)%L,(y+j)%L))
             for x in range(L) for y in range(L)
             for i,j in [(1,0),(0,1),(1,-1)]]
    assert len(set(frozenset(e) for e in edges))==3*L*L
    for h in range(1,L):
        assert sum((a[0]<h)!=(b[0]<h) for a,b in edges)==4*L
    for j in range(1,2*L+1):
        for k in range(1,2*L-j+1):
            assert max(2*L-j,2*L-k)>=L
print("all triangular seams and nonzero crossing jumps passed for sides 3..20")
