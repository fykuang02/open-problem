"""Geometry and elementary event bounds for the two-row construction."""
from fractions import Fraction as F
from itertools import product
D = [(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
def around(x,y):
    return {(x+i,y+j) for i,j in D}
def B(A):
    shell = set().union(*(around(x,y) for x,y in A))
    return len(shell-A) + sum(bool(around(x,y)-A) for x,y in A)
assert [j for j,(a,b) in enumerate(D) if 2*a+b<0] == [2,3,4]
assert B(set(product(range(2),range(2)))) == 14
for y in (0,1):
    assert len(around(0,y) & set(product(range(-1,2),range(2)))) == 4
for i in range(2,101):
    previous = {(i-1,j) for j in (0,1)}
    R = set(product(range(i-1,i+2),range(-1,3)))
    for j in (0,1):
        assert around(i,j) <= R
        assert len(around(i,j)&previous) == 2
        previous.add((i,j))
x = F(18,1000)  # 6 e delta, using e < 3
assert 4*x/(1-x)**2 < F(1,2) and F(12,1000)<F(1,2)
print("initial eligible 14, interior supports 4, growth stages checked 99")
print("forward interference upper bound",4*x/(1-x)**2)
