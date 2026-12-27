"""Finite spherical three-body nullspaces in rational monomial coordinates."""
from itertools import combinations_with_replacement, product
from math import comb, factorial, prod
from fractions import Fraction as F
from collections import Counter
import sympy as sp

M=5
def basis(n,q):
    return [tuple(x.count(i) for i in range(M))
            for x in combinations_with_replacement(range(M),n) if sum(x)==q]

def annih(v,m):
    if v[m]==0:
        return 0,v
    w=list(v)
    w[m]-=1
    return v[m],tuple(w)

def kernel(n,q):
    V=basis(n,q)
    rows={}
    for j,v in enumerate(V):
        for i,k,l in product(range(M),repeat=3):
            a,w=annih(v,i)
            b,w=annih(w,k)
            c,w=annih(w,l)
            if a*b*c:
                rows.setdefault((i+k+l,w),[0]*len(V))[j]+=a*b*c
    matrix=sp.Matrix(list(rows.values())) if rows else sp.zeros(0,len(V))
    return [dict(zip(V,col)) for col in matrix.nullspace()]

def lower(v,j):
    ans={}
    for a,x in v.items():
        c,w=annih(a,j)
        if c*x:
            ans[w]=ans.get(w,0)+x*c
    return ans

def dot(v,w):
    return sum(x*w.get(a,0)*prod(F(factorial(m),comb(4,i)**m)
               for i,m in enumerate(a)) for a,x in v.items())

G,=kernel(6,12)
K=kernel(5,10)
assert len(K)==2
b=lower(G,2)
def remove_bright(k):
    f=dot(k,b)/dot(b,b)
    return {a:k[a]-f*b.get(a,0) for a in k}

v=next(d for d in map(remove_bright,K) if dot(d,d)>0)
assert dot(v,b)==0

u=lower(v,2)
pairs=[lower(lower(G,i),4-i) for i in range(5)]
B_u=Counter()
for i,w in enumerate(pairs):
    scale=sp.Rational(5,6)*dot(w,u)/(dot(G,G)*comb(4,i)**2)
    for a,z in w.items():
        B_u[a]+=scale*z
assert dot(u,u)==comb(4,2)*dot(v,v)
beta=dot(B_u,B_u)/dot(u,B_u)
chi=dot(u,B_u)/(dot(u,u)*beta)
p=beta*chi/(1+beta)
print('bright eigenvalue',beta,'square overlap',chi,'exit probability',p)
print('escape coefficient',5*p)

assert beta==sp.Rational(1250,343) and chi==sp.Rational(44,125)
assert p==sp.Rational(440,1593)
for n in (5,6):
    mult=[len(kernel(n,q)) for q in range(4*n+1)]
    assert mult==[(int(abs(q-10)<=2)+int(q==10) if n==5 else int(q==12))
                 for q in range(4*n+1)]
    print('zero-mode dimension at',n,'particles',sum(mult))
# Integrated unnormalized four-photon density in the spin-two multiplicity space.
a=sp.Matrix([1,0]); b=sp.Matrix([sp.sqrt(chi),sp.sqrt(1-chi)])
K0=a*a.T+beta*b*b.T
x,y,z=sp.symbols('x y z')
Y=sp.Matrix([[x,y],[y,z]])
sol=sp.solve(list(K0*Y+Y*K0-2*a*a.T),[x,y,z],dict=True)[0]
assert sp.simplify(beta*(b.T*Y.subs(sol)*b)[0]-p)==0
print('integrated branching identity passed')
# Transfer enumeration and the independent unpaired-count formula.
for Q in range(4,32,2):
    cnt=Counter({(i,i):1 for i in range(3)})
    for _ in range(Q-2):
        nxt=Counter()
        for (last,n),t in cnt.items():
            for i in range(3-last):
                nxt[i,n+i]+=t
        cnt=nxt
    for n in range(Q+1):
        d=Q-n
        assert sum(cnt[i,n] for i in range(3))==sum(
            comb(d,f)*comb((n-f)//2+2*d,2*d) for f in range(n%2,min(n,d)+1,2))
print('orbital and unpaired counts agree through Q=30')
