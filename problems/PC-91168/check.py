"""Two-site algebra, frame identity, and first-mode normalizations. Python 3."""
import itertools as it
import math
from fractions import Fraction
from random import Random

# Only small Gaussian dyadics occur in the 4 by 4 matrix part.
# Each operation in this part is exact in binary64.
r = range(3)
p = [[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]]
i2 = [[1, 0], [0, 1]]


def matrix(fun):
    return [[fun(a, b) for b in range(4)] for a in range(4)]


def ten(x, y):
    return matrix(lambda i,j: x[i//2][j//2]*y[i%2][j%2])


def add(*terms):
    return matrix(lambda i,j: sum(c*m[i][j] for c,m in terms))


def mul(x,y):
    return matrix(lambda i,j: sum(x[i][k]*y[k][j] for k in range(4)))


s = [add((.5,ten(a,i2))) for a in p]
t = [add((.5,ten(i2,a))) for a in p]
identity = ten(i2,i2)
P = add((.25, identity), *((-1,mul(a,b)) for a,b in zip(s,t)))
assert mul(P,P)==P
D = [add((1,a),(-1,b)) for a,b in zip(s,t)]
T = [add((1,a),(1,b)) for a,b in zip(s,t)]
for a in r:
    assert add((1,mul(P,D[a])),(1,mul(D[a],P)))==D[a]
    for b in r:
        rhs = add((.5*(a==b),identity), (-(a==b),P),
                  (-1,mul(s[a],t[b])), (-1,mul(s[b],t[a])),
                  (.5j*((b-a+1)%3-1),T[(-a-b)%3]))
        assert mul(D[a],mul(P,D[b]))==rhs
print('Singlet projection and all 12 two-spin identities passed.')


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


rng=Random(91168)
for _ in range(128):
    x,y=[[Fraction(rng.randint(-9,9),rng.randint(1,8)) for i in r] for j in range(2)]
    z=[x[i-2]*y[i-1]-y[i-2]*x[i-1] for i in r]
    for a,b in it.product(r,repeat=2):
        assert z[a]*z[b]==((dot(x,x)*dot(y,y)-dot(x,y)**2)*(a==b)
                           -dot(y,y)*x[a]*x[b]-dot(x,x)*y[a]*y[b]
                           +dot(x,y)*(x[a]*y[b]+y[a]*x[b]))
print('128 exact rational frame polynomial tests passed.')


def diff(v):
    return [x-y for x,y in zip(v,v[1:]+v[:1])]


for L in range(6,130,2):
    c=[math.cos(2*math.pi*j/L) for j in range(L)]
    s=[math.sin(2*math.pi*j/L) for j in range(L)]
    v=[rng.uniform(-.5,.5) for j in range(L)]
    X,Y=4*dot(c,v)/L,4*dot(s,v)/L
    U=[(X*x+Y*y)/2 for x,y in zip(c,s)]
    b=[L*z for z in diff(U)]
    assert abs(dot(diff(v),b)-dot(b,b)/L)<1e-10
    assert abs(dot(b,b)/L-2*(L*math.sin(math.pi/L)*2)**2*(X*X+Y*Y)/16)<1e-10
    for f in (c,s):
        g=[4*L*z for z in diff(f)]
        assert abs(dot(g,diff(v))-dot(g,b)/L)<1e-9
        assert abs(sum(i*j*k for i,j,k in zip(g,U,b))/L)<1e-9
print('Projection, discrete derivative and odd-harmonic cancellation passed, even L=6..128.')
print('No energy ordering is inferred by this script.')
