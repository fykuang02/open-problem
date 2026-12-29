from fractions import Fraction as F
from itertools import product
# A finite nonuniform background, including two partially filled cells.
m=[F(1,4),F(1),F(3,4),F(1)]
N=sum(m)
assert N==3
w=[x/N for x in m]
V=[[F(1,1+abs(i-j)) for j in range(4)] for i in range(4)]
b=[sum(x*y for x,y in zip(m,row)) for row in V]
B=sum(x*y for x,y in zip(m,b))
def energy(X):
    return sum(V[X[i]][X[j]] for i in range(3) for j in range(i))-sum(b[i] for i in X)+B/2
for X in product(range(4),repeat=3):
    e=energy(X)
    delta=sum(w[y]*(energy(X[:i]+(y,)+X[i+1:])-e)/N for i in range(3) for y in range(4))
    assert delta==-2*e/N-sum(b[i] for i in X)/N**2
    count=sum(w[j]*(1+X[:2].count(j)) for j in range(4))
    assert count<=1+(N-1)*max(w)
print("64 configurations. Weighted energy identity and forgotten-label count bound passed.")
