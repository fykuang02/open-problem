"""Exact finite consistency checks. Python standard library."""
from fractions import Fraction as F
from itertools import product
R = 2
A = list(product(range(-R,R+1), repeat=2))
o = (0,0)
def nbr(z):
    x,y=z
    return ((x-1,y),(x+1,y),(x,y-1),(x,y+1))
def P(v,z):
    return sum((v.get(w,F(0)) for w in nbr(z)),F(0))/4
def K(v):
    return {z:(v[z]+P(v,z))/2 for z in A}
def dot(v,w):
    return sum(v[z]*w[z] for z in A)
n = R*R
delta = {z:F(z==o) for z in A}
u=delta.copy()
g={z:F(0) for z in A}
h=g.copy()
for j in range(n):
    for z in A:
        g[z]+=u[z]
        h[z]+=(n-1-j)*u[z]
    u=K(u)
def lap(v):
    return {z:v[z]-P(v,z) for z in A}
assert all(lap(g)[z]==2*(delta[z]-u[z]) and lap(h)[z]==2*(n*delta[z]-g[z]) for z in A)
assert n/2<=sum(g.values())<=n and dot(g,lap(g))<=2*g[o] and dot(h,lap(h))<=2*n*h[o]
print("Green identities, T, energies",sum(g.values()),dot(g,lap(g)),dot(h,lap(h)))
# Solve (I-P)G=delta, then solve hit-before-exit with absorbing center independently.
def solve(hit):
    m=[[F(z==w)-F(w in nbr(z) and not (hit and z==o),4) for w in A]+[delta[z]] for z in A]
    for j in range(len(A)):
        m[j]=[v/m[j][j] for v in m[j]]
        for i in range(len(A)):
            if i!=j:m[i]=[a-m[i][j]*b for a,b in zip(m[i],m[j])]
    return {z:m[i][-1] for i,z in enumerate(A)}
G=solve(False)[o]
r=P(solve(True),o)
assert r==1-1/G
print("center Green, return probability, P(at least 7 departures)",G,r,r**6)
