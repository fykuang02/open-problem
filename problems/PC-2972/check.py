from itertools import product
from fractions import Fraction as F
from math import comb
# Cube, edge weights 2 or 3 on satisfaction and 1 otherwise.
sites=range(8)
edges=[(i,i^(1<<j)) for i in sites for j in range(3) if i<(i^(1<<j))]
def w(s):
    out=1
    for i,j in edges:
        if s[i]*s[j]==(-1)**(i+j+i//2):
            out*=2+i%2
    return out
states=list(product((-1,1),repeat=8))
W=list(map(w,states))
# Each conditional compressed child law is a probability on 0,1,2 positive slots.
def merge(A,B):
    # Equal-size children, allocation (2,0),(0,2) or (1,1).
    a=A[2]+A[1]/2
    b=B[2]+B[1]/2
    cross=[(1-a)*(1-b),a+b-2*a*b,a*b]
    return tuple((x+y+2*z)/4 for x,y,z in zip(A,B,cross))
cache={}
for bits in product((0,1),repeat=8):
    layer=[tuple(F(int(i==2*t)) for i in range(3)) for t in bits]
    while len(layer)>1:
        layer=[merge(layer[i],layer[i+1]) for i in range(0,len(layer),2)]
    cache[bits]=layer[0]
hist=[0]*3
mom=[0]*3
for i,s in enumerate(states):
    for j,t in enumerate(states):
        bits=tuple(int(a==b) for a,b in zip(s,t))
        a=W[i]*W[j]
        q=F(sum(bits),4)-1
        for l in range(3):
            hist[l]+=a*cache[bits][l]
            mom[l]+=a*q**l
assert sum(W)**2==sum(hist)==mom[0]
assert hist[2]-hist[0]==mom[1]
assert hist[2]+hist[0]-hist[1]==mom[2]
print('cube pairs',len(states)**2,'mass, first and second moments exact')
# Bound 64 exp(-h^2/12) sqrt(6/(2 pi)) [1/h + 1/(24-h)].
h=F(83,10)
x=h*h/12
s=term=F(1)
for j in range(1,30):
    term*=x/j
    s+=term
assert F(978,1000)**2>F(3)/F(314,100) # pi>3.14
u=64*F(978,1000)*(1/h+1/(24-h))/s
assert u<F(371,10000) and 25*F(371,10000)<1
print('conservative rational bound on E p^2 below 0.0371')
