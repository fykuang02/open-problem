"""Special fibers. Exact integer/rational polynomials, one modular nonvanishing test."""
import sympy as S
import numpy as np
from itertools import product
from math import comb
X,g=S.symbols("X g")
def matrix(l,ring=False,swap=False):
    n=l+1
    words=[x for x in product((0,1),repeat=2*n if ring else l) if not ring or sum(x)==n]
    ix={x:i for i,x in enumerate(words)}
    A=S.zeros(len(ix))
    a,b=(1,2) if swap else (2,1)
    for j,x in enumerate(words):
        def flip(rate,weight,*pos):
            y=list(x)
            for u in pos:y[u]^=1
            A[j,j]-=rate
            A[ix[tuple(y)],j]+=weight*rate
        for i in range(len(x)-1):
            if x[i]>x[i+1]:flip(1 if ring else 2,1,i,i+1)
        if ring:
            if x[-1]>x[0]:flip(1,0,0,-1)
        else:
            if x[0]==0:flip(a,g,0)
            if x[-1]==1:flip(b,1,-1)
    return A
def red(x):
    return S.Poly(x,g,domain=S.QQ).rem(Q).as_expr()
def rankcheck(A,B,P,r):
    Ap=np.array(A.subs(g,0),dtype=np.int64)
    Cp=Ap+r*np.eye(len(Ap),dtype=np.int64)
    m=comb(l,r-1)
    w=1
    F=Cp.copy()
    while len(Ap)-S.Matrix(F).rank()<m:
        F=F@Cp
        w+=1
        assert w<=m
    assert w==m or (l,r,w,m)==(4,3,5,6)
    # Projection to the -r primary space times a power detecting its largest block.
    p=1000003
    n=l+1
    U=np.eye(len(B),dtype=np.int64)
    V=np.random.default_rng(4550+l+r).integers(0,p,len(B),dtype=np.int64)
    for a in range(1,n+1):
        for _ in range((w-1) if a==r else n*n+1):
            V=(B@V+a*V)%p
    assert np.any(V)
    if w<m:
        mr=sum(x==-r for x in np.diag(B))
        assert mr>n*n+1
    return w
for l in range(1,5):
    A=matrix(l)
    P=A.charpoly(X).as_expr()
    assert matrix(l,swap=True).charpoly(X).as_expr()==P
    D=S.Poly(S.discriminant(P,X),g)
    assert D.eval(1)!=0
    parts=[(f,e) for f,e in D.factor_list()[1] if f.eval(0)!=0]
    assert max(e for _,e in parts)<=2
    Q=S.Poly(S.prod(f.as_expr() for f,e in parts if e==2),g,domain=S.QQ)
    if Q.degree():
        a,b=S.Poly(S.subresultants(P,S.diff(P,X),X)[-2],X).all_coeffs()
        inv=S.invert(S.Poly(a,g,domain=S.QQ),Q).as_expr()
        r=red(-b*inv)
        pp=S.Poly(P,X).all_coeffs()
        q=[1]
        for h in pp[1:-1]:q.append(red(h+r*q[-1]))
        assert red(pp[-1]+r*q[-1])==0
        for swap in (False,True):
            B=matrix(l,swap=swap)
            M=S.eye(B.rows)
            for h in q[1:]:
                M=B*M+h*S.eye(B.rows)
                M=M.applyfunc(red)
            assert M==S.zeros(M.rows)
    B=np.array(matrix(l,True),dtype=np.int64)
    for swap in (False,True):
        sizes=[rankcheck(matrix(l,swap=swap),B,P,r) for r in range(1,l+2)]
        print('L',l,'swapped',swap,'nodes',Q.degree(),'open largest blocks',sizes,flush=True)
