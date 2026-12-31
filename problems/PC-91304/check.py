# Polynomial times exp(-x^2/2) oscillator example in rational arithmetic.
from fractions import Fraction as F
def add(*args):
    return [sum(a[i] for a in args if i<len(a)) for i in range(max(map(len,args)))]
def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c
def der(a,k):
    return add([(i+1)*x for i,x in enumerate(a[1:])],[0]+[-k*x for x in a])
def shift(a,k,e):
    return add(mul([-F(1,2)],der(der(a,k),k)),mul([-e,0,F(1,2)],a))
for g in ([1],[-1,0,2],[2,0,5,0,1]):
    u=shift(shift(g,2,F(1,2)),2,F(1,2))
    v=shift(shift([0]+g,2,F(3,2)),2,F(3,2))
    # a=exp(-x^2/2), b=x*a, W=-exp(-x^2)
    residual=add([0]+u,[-x for x in v],der(der(der(g,1),1),3))
    assert not any(residual)
    print("Wronskian identity for degree",len(g)-1)
for x,y in [(1,2),(-5,2),(1,-3)]:
    for a,b in [(3,-1),(7,0),(5,2)]:
        assert ((x*x-y*y)*(a*a-b*b)-4*a*b*x*y)==(a*x-b*y)**2-(b*x+a*y)**2
print("rank difference checked")
