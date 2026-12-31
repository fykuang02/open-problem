"""Exact pruned lower chain. Truncated capped entries use -1 for unavailable."""
R, D = 6, 4
K = 2*R+1
states = [tuple(D if abs(i)<=1 else -1 for i in range(-R,R+1))]
idx = {states[0]:0}
edges = []
for v in states:
    row = []
    for j,h in enumerate(v):
        w = list(v)
        gain = int(h == D)
        if h>=0:
            for k in range(max(0,j-1),min(K,j+2)):
                w[k] = max(w[k], h+1)
        if gain:
            w = [max(-1,w[i]-1) if 0<=i<K else -1 for i in range(j-R,j+R+1)]
        w = min(tuple(w),tuple(reversed(w)))
        if w not in idx:
            idx[w] = len(states)
            states.append(w)
        row.append(idx[w])
    edges.append((v.count(D),row))
print('reachable classes',len(edges))
scale = 10**10
V = [0]*len(edges)
for _ in range(65):
    V = [(g*scale+sum(V[j] for j in row))//K for g,row in edges]
a = min(g*scale+sum(V[j] for j in row)-K*V[i] for i,(g,row) in enumerate(edges))
print('minimum drift numerator', a, 'denominator',scale)

assert len(edges) == 373088 and a == 36115511986

from fractions import Fraction as F
from math import factorial
s = F(12,5)
u,v = 1/(s+3), 1/(s+2)
r = F(11481,10000)
rho = F(61045,100000)
assert u+2*u*r<rho and v+(u+v)*r<rho*r
x = s/F(4863,1000)
# Taylor with positive remainder after an even number of terms
low = sum((-x)**i/factorial(i) for i in range(12))
assert rho < low
print("upper matrix witness", r, rho, "speed < 4.863")
