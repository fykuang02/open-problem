"""Exact finite checks for the shell argument. Standard Python 3.10+."""
from fractions import Fraction as F
from itertools import product, combinations
from math import prod
from functools import lru_cache

def check(condition):
    if not condition:
        raise AssertionError("counterexample")

def ladder():
    # A 2 by n open ladder, no external field. The column c carries weight
    # 3 for an aligned pair. Across columns every agreement has weight 2.
    n = 14
    V = tuple(product((-1,1), repeat=2))
    bond = {c:prod(c) for c in V}
    def w(c):
        return 3 if bond[c]==1 else 1
    def b(c,d):
        return 2**sum(x==y for x,y in zip(c,d))
    @lru_cache(None)
    def tail(r,c):
        return 1 if r==0 else sum(b(c,d)*w(d)*tail(r-1,d) for d in V)
    @lru_cache(None)
    def path(r,c,d):
        if r==1:
            return b(c,d)
        return sum(b(c,t)*w(t)*path(r-1,t,d) for t in V)
    Z = sum(w(c)*tail(n-1,c) for c in V)
    @lru_cache(None)
    def joint(idx,x):
        check(all(i<j for i,j in zip(idx,idx[1:])))
        return F(tail(idx[0],x[0])*tail(n-1-idx[-1],x[-1])*prod(map(w,x))
                 *prod(path(j-i,c,d) for i,j,c,d in zip(idx,idx[1:],x,x[1:])),Z)
    def one(i,c):
        return joint((i,),(c,))
    m = sum(one(0,c)*bond[c] for c in V)
    def signal(i,c):
        return sum((bond[d]-m)*joint((0,i),(d,c)) for d in V)/one(i,c)
    def pair(i,j,c,d):
        return joint((i,j),(c,d))
    def project(i,j,f,d):
        return sum(f(i,c)*pair(i,j,c,d) for c in V)/one(j,d)
    var = [None]+[sum(one(i,c)*signal(i,c)**2 for c in V) for i in range(1,n)]
    count = 0
    for i,j in combinations(range(1,n),2):
        check(var[i]>var[j]>0)
        check(all(project(i,j,signal,d)==signal(j,d) for d in V))
        err = sum(pair(i,j,c,d)*(signal(i,c)-signal(j,d))**2
                  for c,d in product(V,repeat=2))
        check(err==var[i]-var[j])
        count += 1
    print("ladder: exact nested projections and losses",count)
    S = tuple(product(V,repeat=2))
    count = 0
    for i,j,k,l in ((1,2,4,6),(2,4,5,9),(2,6,8,12),(3,4,8,13)):
        hs = 0
        for c,d in S:
            pred = 0
            for a,b0 in S:
                p = joint((i,j,k,l),(a,b0,c,d))
                kernel = p/(pair(i,j,a,b0)*pair(k,l,c,d))-1
                check(kernel==pair(j,k,b0,c)/(one(j,b0)*one(k,c))-1)
                pred += pair(i,j,a,b0)*kernel*signal(i,a)
                hs += pair(i,j,a,b0)*pair(k,l,c,d)*kernel**2
                count += 1
            check(pred==signal(k,c))
        check(hs>0)
    print("ladder: exact two-layer density factorizations",count)
    ngrid = 0
    for start in range(1,5):
        for length in range(4, n-start-1):
            error = sum(var[i]-var[i+1] for i in range(start,start+length))
            cap = sum(var[i]-var[i+2] for i in range(start,start+length))
            check(error<=cap<=2*var[start])
            ngrid += 1
    print("sliding shell grids",ngrid)

def matmul(A,B):
    return tuple(tuple(sum(a*b for a,b in zip(row,col)) for col in zip(*B))
                 for row in A)

def spectral():
    # A nondiagonalizable contraction. Forward and backward estimates must
    # be phrased with a strict gap, not with equality at a spectral radius.
    T = ((F(1,3), F(1,12),0),(0,F(1,3),0),(0,0,F(1,8)))
    A = ((F(3),-F(3,4),0),(0,F(3),0),(0,0,F(8)))
    I = ((1,0,0),(0,1,0),(0,0,1))
    check(matmul(T,A)==matmul(A,T)==I)
    q = F(1,5)
    check(F(1,4)>q and q**5>F(1,2**12))
    B = I
    for m in range(1,100):
        B = matmul(B,A)
        # Frobenius upper bound on the high spectral inverse norm.
        invsq = sum(B[i][j]**2 for i,j in product(range(2),repeat=2))
        if 4*q**(2*m)*invsq<1:
            break
    check(m<99 and (F(1,8)/q)**m<1)
    print("nonnormal example: sufficient record gap",m)
    # Counterexample to using convergence on each fixed input alone.
    # The invisible basis vector e_j moves to e_{j+1}. Bounded operators
    # T_j=(1/3) e_{j+1} e_j^* tend strongly to zero on each fixed vector,
    # but f_j=3^{-j} e_j has a nonzero normalized orbit at every record.
    for j in range(3,100):
        a,b = F(1,3**j),F(1,3**(j+1))
        check(a>=F(1,4**j) and b==a/3 and b/q**(j+1)>a/q**j)
    print("moving-coordinate example: record checks",97)

if __name__=="__main__":
    ladder()
    spectral()
