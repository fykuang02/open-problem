"""Small rectangular maximal inequality and finite path echo."""
from itertools import product
from math import cos,sin
def signs(n):
    return list(product((-1, 1),repeat=n))
def labels(n):
    return [tuple(x*y for x in a for y in b) for a,b in product(signs(n),repeat=2)]
def rectangle(a,n,x,y):
    return sum(a[i*n+j] for i in range(x) for j in range(y))
def times(a,b):
    return tuple(x*y for x,y in zip(a,b))
for n in (2,3,4):
    z=labels(n)
    h=tuple(((7*i+3)%13)-6 for i in range(n*n))
    for i in range(n*n):
        for j in range(n*n):
            assert sum(x[i]*x[j] for x in z)==len(z)*(i==j)
    u=sum(max(rectangle(times(h,x),n,k,l)**2 for k in range(n+1) for l in range(n+1)) for x in z)
    assert u <= 16*len(z)*sum(v*v for v in h)
    print("side",n,"sum of maximal squares",u)
n=2
t=1.7
g=.08
def evolve(d,v,t):
    w=v[:]
    for k in range(1,60):
        v=[1j*t/k*(d[i]*v[i]+sum(v[j] for j in adj[i])) for i in range(9)]
        w=[x+y for x,y in zip(w,v)]
    assert max(map(abs,v))<1e-16
    assert abs(sum(abs(x)**2 for x in w)-1)<1e-12
    return w
p=list(product(range(3),repeat=2))
adj=[[j for j,(u,v) in enumerate(p) if abs(x-u)+abs(y-v)==1] for x,y in p]
v=[(cos(t*2**.5)+1)/2, -1j*sin(t*2**.5)/2**.5, (cos(t*2**.5)-1)/2]+[0]*6
w=evolve([0]*9,v,t)
assert max(abs(w[3*i]-v[i].conjugate()) for i in range(3))<1e-13
f={}
for a in signs(4):
    b=evolve([g*rectangle(a,n,x,y) for x,y in p],v,t)
    f[a]=sum(abs(x-y)**2 for x,y in zip(b,w))
    assert abs(f[a]-(2-2*sum((x.conjugate()*y).real for x,y in zip(b,w))))<1e-13
F=[sum(f[times(a,z)] for z in labels(n))/16 for a in signs(4)]
assert 0 < min(F) <= max(F) <= (g*n*t)**2
assert sum((u-sum(F)/16)**2 for u in F)/16 <= 128*(g*t)**2+8*n*n*(g*t)**4
print("16 disorder samples, 16 label vectors each, echo range %.9f to %.9f"%(min(F),max(F)))
