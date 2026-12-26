"""Exact local checks for STRONG.md, standard library."""
from fractions import Fraction as Q
from itertools import product


def require(ok):
    if not ok:
        raise ArithmeticError("identity failed")


def scalar():
    e = Q(813065, 1000000)
    r = Q(7, 16)
    t = Q(21, 100)
    def polynomial(d):
        m = Q(1, 8) + d + t*t*(r-d)
        add = (1-t)*(e/2+Q(1, 4)+8*d) + t*t*(e/2+8*r-4*d)
        rem = (e/2-4*d)/r
        return 28000000000*(m*(Q(5729, 1000)-rem)-add)
    c = polynomial(0)
    b = (polynomial(1)-polynomial(-1))/2
    a = polynomial(1)-c-b
    require(a > 0 and b*b < 4*a*c)
    print("quadratic", a, b, c, "discriminant", b*b-4*a*c)


# A single hopping bond or onsite term suffices, since the commutators
# with a fixed test operator are linear in the Hamiltonian. Check with
# interleaved site modes to exercise fermionic signs.
def matrix(n, u, v):
    size = 1 << (2*n)
    def add(*terms):
        ans = {}
        for factor, op in terms:
            for pair, x in op.items():
                ans[pair] = ans.get(pair, 0) + factor*x
        return {pair: x for pair, x in ans.items() if x}
    def adj(op):
        return {(j,i): x for (i,j), x in op.items()}
    def mul(A, B):
        ans = {}
        for (i,j), x in A.items():
            for (k,l), y in B.items():
                if j == k:
                    ans[i,l] = ans.get((i,l),0) + x*y
        return {pair: x for pair, x in ans.items() if x}
    def comm(A, B):
        return add((1, mul(A,B)),(-1, mul(B,A)))
    def c(i, other=None):
        return {(s^(1<<i),s): (-1)**((s & ((1<<i)-1)).bit_count())
                for s in range(size) if (s>>i)&1 and
                (other is None or (s>>(i^1))&1 == other)}
    I = range(2*n)
    C, A, B = [[c(i,b) for i in I] for b in (None,0,1)]
    def kinetic(X):
        return add(*[(-v, mul(adj(X[i]),X[j])) for i,j in product(I,repeat=2)
                     if i%2==j%2 and abs(i//2-j//2)==1])
    N = {(s,s): s.bit_count() for s in range(size)}
    D = {(s,s): sum((s>>(2*x))&3 == 3 for x in range(n)) for s in range(size)}
    T, TA, TB = map(kinetic, (C,A,B))
    H = add((1,T), (u,D))
    def numerator(F):
        W = add(*[(1,mul(adj(f),comm(H,f))) for f in F])
        return add((1,W),(1,adj(W)))
    require(numerator(C) == add((-2,T),(-4*u,D)))
    for x,y in [(1,0),(0,1),(1,1),(100,21)]:
        F = [add((x,adj(A[i])),(y,adj(B[i]))) for i in I]
        fac = -2*x*(x-y)
        expect = add((fac-2*y*y,T),(fac,TA),(-fac,TB),(2*u*y*y,N),(-4*u*y*y,D))
        require(numerator(F) == expect)
        mass = add(*[(1,mul(adj(f),f)) for f in F])
        require(mass == add((2*x*x*n,{(s,s):1 for s in range(size)}),
                            (y*y-2*x*x,N), (2*(x*x-y*y),D)))
    require(numerator(B) == add((-2,T),(2,TA),(-2,TB),(-4*u,D)))
    require(add(*[(1,mul(adj(f),f)) for f in B]) == add((2,D)))
    require(add(*[(1,mul(adj(f),f)) for f in C]) == add((1,N)))
    eta = add(*[((-1)**x, mul(adj(C[2*x]),adj(C[2*x+1]))) for x in range(n)])
    require(comm(H,eta) == add((u,eta)))
    require(comm(adj(eta),eta) == add((n,{(s,s):1 for s in range(size)}),(-1,N)))
    if n == 2 and v == 1:
        lhs = add(*[(1,op) for i in I for op in
                    [mul(comm(B[i],T),adj(B[i^2])),mul(adj(B[i^2]),comm(B[i],T))]])
        require(lhs == add((1,mul(T,T)),(-1,N)))
    print("PASS Fock matrices",size,"onsite",u,"hopping",v)


if __name__ == "__main__":
    scalar()
    for params in ((1,8,0),(2,0,1),(3,8,1)):
        matrix(*params)
