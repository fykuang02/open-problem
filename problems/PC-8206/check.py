"""Exact finite tests of the common germ, divisor and companion embedding."""
from itertools import product
import sympy as s

g, X, B = s.symbols("g X B")
half = s.Rational(1,2)

def build(L, periodic, swapped=False):
    N = 2*(L+1) if periodic else L
    basis = [b for b in product(range(2),repeat=N)
             if not periodic or sum(b)==L+1]
    ind = {b:i for i,b in enumerate(basis)}
    M = s.zeros(len(basis))
    a,b = (half,1) if swapped else (1,half)
    for j,v in enumerate(basis):
        def jump(sites,rate=1,weight=1):
            w = list(v)
            for i in sites:
                w[i] ^= 1
            M[j,j] -= rate
            M[ind[tuple(w)],j] += rate*weight
        for i in range(N-1):
            if v[i] and not v[i+1]:
                jump((i,i+1))
        if periodic:
            if v[-1] and not v[0]:
                jump((-1,0),weight=g**2)
        else:
            if not v[0]:
                jump((0,),a,g)
            if v[-1]:
                jump((-1,),b)
    return M*half if periodic else M

def krylov(A,v,k):
    vs = [v]
    for _ in range(k-1):
        vs.append(A*vs[-1])
    return s.Matrix.hstack(*vs)

for L in range(1,4):
    n = L+1
    O = build(L,False)
    P = O.charpoly(X).as_expr()
    assert P == build(L,False,True).charpoly(X).as_expr()
    # Expand the proposed current and eigenvalue through B**4.
    logg = -sum(s.binomial(2*n*k,n*k)*B**k/(2*k) for k in range(1,5))
    e = -sum(s.binomial(2*n*k-2,n*k-1)*B**k/(2*k) for k in range(1,5))
    f = s.exp(logg).series(B,0,5).removeO()
    assert s.Poly(P.subs({g:f,X:e}),B).rem(s.Poly(B**5,B)).is_zero
    H = build(L,True)
    q = H.charpoly(X).as_expr()
    assert s.rem(q,P,X)==0
    h = 3
    A,C = O.subs(g,h),H.subs(g,h)
    M = s.zeros(C.rows)
    for c in s.Poly(P.subs(g,h),X).all_coeffs():
        M = C*M + c*s.eye(C.rows)
    w = M.nullspace()[0]
    E = krylov(C,w,A.rows)
    F = krylov(A,s.eye(A.rows)[:,0],A.rows)
    T = E*F.inv()
    assert T.rank() == A.rows and C*T == T*A
    print("L",L,"deg",A.rows,"ring dim",C.rows,"symbolic divisor OK",
          "embedding rank at g=3",T.rank())
