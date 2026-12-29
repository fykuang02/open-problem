"""Check static reaction geometry on an offset lattice."""
from itertools import product
from math import hypot, sqrt

def opening(h):
    return sqrt(h*(2-h))

def force(h,u):
    c = 1-h
    z = hypot(c,u)
    # use rationalized overlap to avoid cancellation
    f = ((h*(2-h)-u*u)/h/(1+z))**2
    return f*c/z, f*u/z

def tests(h,a=.5,m=10):
    u = a*opening(h)
    assert abs(hypot(1-h,opening(h))-1)<1e-14
    table = {i:force(h,i*u/m) for i in range(-m,m+1)}
    grid = range(m+1)
    direct = 0
    for i,j,k in product(grid,repeat=3):
        x,v = table[j-i]
        y,w = table[k-j]
        direct = max(direct,hypot(x-y,v-w))
    reduced = max(hypot(table[i][0]-table[j][0],table[i][1]+table[j][1])
                  for i,j in product(grid,repeat=2))
    assert abs(direct-reduced)<1e-13
    return direct,2*table[m][1]

print("h   grid B*/F   alternating / (F (F/k)^0.25)")
for h in [0.015,0.001,1e-5,1e-7,1e-9]:
    direct,alternating = tests(h)
    scaled = alternating/sqrt(2*h)
    print("%g  %.9f  %.9f" % (h,direct,scaled))
assert abs(direct-7/16)<1e-8
assert abs(scaled-9/16)<1e-8
