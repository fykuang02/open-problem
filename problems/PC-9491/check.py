"""Exact Laurent algebra for a generic polarized generator and finite examples."""
import sympy as s
from itertools import permutations
x,y,w=s.symbols("x y w")
z=1/(x*y)
t=(x,y,z)
u=tuple(q-1 for q in t)
U=s.prod(u)
a=tuple(1-1/q for q in t)
assert s.cancel(sum((1+q)*b for q,b in zip(t,a))-U)==0
for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
    assert s.cancel(2*a[k]+(1+t[i])*u[j]+(1+t[j])*u[i])==0
print("generic homological equation verified")

def Laurent(expr,*var):
    top,den=s.fraction(s.cancel(expr))
    assert len(s.Poly(den,*var).terms())==1
    return top/den
def split(name,P):
    A,B,C=s.symbols("A B C")
    p=P(A,B,C)
    h=p.subs({A:1,B:1,C:1})
    def rem(i,j,k):
        return p.subs({A:i,B:j,C:k})-h
    F=Laurent(2*rem(1,w,1/w)/((w-1)*(1/w-1)),w)
    assert s.cancel(F-F.subs(w,1/w))==0
    R=rem(*t)
    f=[(F.subs(w,t[j])+F.subs(w,t[k]))/2 for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]]
    A0=Laurent(2*R/U-sum(f[i]/u[i] for i in range(3)),x,y)
    B0=[Laurent(((1+t[i])*R-f[i]*u[j]*u[k])/u[i],x,y) for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]]
    # Derivative of the all-local remainder plus the bilocal in canonical variables.
    As=A0+sum(f[i]/u[i] for i in range(3))
    Bs=[B0[i]+f[i]*U/u[i]**2 for i in range(3)]
    assert s.cancel(sum(a[i]*u[i]*Bs[i] for i in range(3))-R*U)==0
    for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
        assert s.cancel(As*a[k]*u[k]+Bs[i]+Bs[j])==0
    print(name,"nearest coefficient",h,"quadratic multiplier",s.expand(F))
def asym(*t):
    return sum(i**3/j for i,j,k in permutations(t))/6
split("two-bond",lambda *t:s.prod(1+q for q in t))
split("three-bond",lambda *t:s.prod(1+q+q**2 for q in t))
split("asymmetric stretch pattern",asym)
split("zero residues",lambda *t:s.prod(q-1 for q in t))
