"""Exact low Choi moments. Optional large-q bounds from the diamond count."""
from itertools import permutations
from fractions import Fraction as F
from math import comb
import sympy as sp

def cyc(x,y):
    p=[x.index(i) for i in y]
    used=set()
    n=0
    for j in range(len(p)):
        if j not in used:
            n+=1
            while j not in used:
                used.add(j)
                j=p[j]
    return n

def moments(k,q):
    P=list(permutations(range(k)))
    m=len(P)
    z=sp.Rational(1,q)
    a=sp.Matrix(m,m,lambda i,j:z**(k-cyc(P[i],P[j])))
    w=a.multiply_elementwise(a).inv()
    e=a[:,0]
    g=a[:,P.index(tuple(range(1,k))+(0,))]
    v=e.multiply_elementwise(g)
    f=lambda x:a*sp.diag(*x)*w*sp.diag(*x)*a
    V=w*v
    M=lambda L,R:(V.T*L.multiply_elementwise(R)*V)[0]*q**(4*(k-1))
    u=(v.T*V)[0]*q**(2*(k-1))
    assert M(g*g.T,e*e.T)==u*u
    return u,M(f(g),e*e.T),M(f(g),f(e))

def deficit(a,b):
    # Moments of the four-layer normalized singular-value squares.
    m=[a[0]**2,a[1],a[2]]
    n=[b[0]**2,b[1],b[2]]
    assert all(r[2]>r[1]>r[0] for r in (m,n))
    return sum((m[i+1]-m[i])**2/(2*(n[i+1]-n[i])) for i in range(2))

def tell(q):
    u,v=moments(2,q),moments(3,q)
    x=u[0];y=v[0]
    assert x==sp.Rational(2*q*q,q*q+1)
    c=(y-x)/(x-1)
    d=sp.sqrt(c*c-4*(c-x))
    lo,hi=(c-d)/2,(c+d)/2
    G=((hi-1)*lo*sp.log(lo)+(1-lo)*hi*sp.log(hi))/(hi-lo)
    extra=deficit(u,v)
    print("q =",q,"moments2",*u,"moments3",*v)
    print("gain over 2*single =",extra,"rate <=",sp.N(1-(G/2+extra/4)/sp.log(q),10))

def nc_transform(c):
    m=[1]
    for n in range(1,len(c)):
        p=[1]+[0]*(n-1)
        val=0
        for j in range(1,n+1):
            p=[sum(p[k]*m[i-k] for k in range(i+1)) for i in range(n)]
            val+=c[j]*p[n-j]
        m.append(val)
    return m

if __name__=="__main__":
    for q in (2,3,4,10):tell(q)
    m=nc_transform(nc_transform([(comb(2*k,k)//(k+1))**2 for k in range(10)]))
    print("large-q diamond moments",m)
    assert m[:4]==[1,1,6,54]
    extra=F(2,4)-F(9,32)+F(1,48)
    print("large-q deficit per layer >=", (1+extra)/4)
