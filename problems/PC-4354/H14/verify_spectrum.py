"""Exact checks for SPECTRUM.md and ZERO_FIELD.md. Python 3.10+, no packages."""
from fractions import Fraction as Q
from itertools import product

def check(test, message):
    if not test:
        raise ArithmeticError(message)

def transpose(A):
    return [list(row) for row in zip(*A)]

def matmul(A, B):
    C = [[0]*len(B[0]) for _ in A]
    for row, out in zip(A, C):
        for i, x in enumerate(row):
            if x:
                for j, y in enumerate(B[i]):
                    out[j] += x*y
    return C

def add(A, B, sign=1):
    return [[x + sign*y for x, y in zip(a,b)] for a,b in zip(A,B)]

def bracket(A,B):
    return add(matmul(A,B), matmul(B,A), -1)

def annihilator(i):
    C = [[0]*64 for _ in range(64)]
    bit = 1 << i
    for j in range(64):
        if j & bit:
            C[j ^ bit][j] = (-1)**((j & (bit-1)).bit_count())
    return C

def local():
    basis = [annihilator(i) for i in range(6)]
    identity = [[int(i==j) for j in range(64)] for i in range(64)]
    zero = [[0]*64 for _ in range(64)]
    for i, A in enumerate(basis):
        for j, B in enumerate(basis):
            check(add(matmul(A,transpose(B)),matmul(transpose(B),A)) ==
                  (identity if i==j else zero), 'CAR with adjoint')
            check(add(matmul(A,B),matmul(B,A))==zero, 'CAR annihilators')
    x,X,a,A,b,B = basis
    h = [[(-1)**((i&3).bit_count())*val for val in row]
         for i,row in enumerate(identity)]
    F = add(matmul(x,A),matmul(a,X))
    G = add(matmul(a,B),matmul(b,A))
    K = add(matmul(transpose(F),F),matmul(F,transpose(F)))
    T = bracket(transpose(G),F)
    check(bracket(h,G)==zero,'site parity and G')
    first = bracket(h,F)
    for P, C, sign in ((F,K,-1),(G,T,1)):
        rhs = [[2*sign*x for x in row] for row in matmul(h,C)]
        check(bracket(transpose(P),first)==rhs,'double commutator')
    M = [[4*abs(x)+7*abs(y) for x,y in zip(row,col)] for row,col in zip(K,T)]
    W = matmul(transpose(M),M)
    v = [1]*64
    for _ in range(3):
        v = [1+sum(x*y for x,y in zip(row,v)) for row in W]
    wv = [sum(x*y for x,y in zip(row,v)) for row in W]
    check(min(v)>0 and all(n<=324*d for n,d in zip(wv,v)), 'weighted rows')
    maximum = max(Q(n,d) for n,d in zip(wv,v))
    check(maximum == Q(11420753096,35515145) and 324==18**2, 'tight certificate row')
    print('PASS three-orbital CAR and interaction, dimension',len(v),
          'max (Wv)/v',maximum,'< 324')

# Powers of z=exp(i*pi/3) as coefficients on (1,z), z^2=z-1.
roots = ((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]

def fourier():
    grid = list(product(range(6),repeat=2))
    directed = [((1,0),1),((-1,0),1),((0,1),-1),((0,-1),-1)]
    # twice the cosine at each grid point
    c = (2,1,-1,-2,-1,1)
    for i,x in enumerate(c):
        check(tuple(u+v for u,v in zip(roots[i],roots[-i]))==(x,0),'cosine')
    def d(q):
        return c[q[0]]-c[q[1]]
    def eps(q):
        return -c[q[0]]-c[q[1]]
    # Fourier transform of 4 sqrt(2) V U_xy, ordered up/down indices.
    # Off the antidiagonal the sum over x vanishes.
    for p in grid:
        sums = [sum(roots[dot(p,r)%6][i] for r in grid) for i in range(2)]
        check(sums==[36*int(p==(0,0)),0],'translation selection')
    for k in grid:
        s0=s2=0
        for l in grid:
            t=tuple((-i-j)%6 for i,j in zip(k,l))
            re=im=0
            for r in grid:
                for e,sign in directed:
                    y=(r[0]+e[0],r[1]+e[1])
                    for z in (r,y):
                        u,v=roots[(dot(k,z)+dot(l,r)+dot(t,y))%6]
                        re+=sign*u
                        im+=sign*v
            check(im==0 and re==36*(d(l)+d(t)), 'real-space pair transform')
            weight=Q((d(l)+d(t))**2,32*36)
            s0+=weight
            s2+=weight*(eps(l)+eps(t))**2
        X,Y=[Q(2+c[i],4) for i in k]
        check(s0==(X+Y)/4 and s2==3*(X*X+Y*Y)-4*X*Y, 'kinetic moments')
        check(2*s0<=1 and s0*s2<=1,'kinetic inequality')
    # Constant terms of (z+z^-1)^a for a=1,...,4.
    moments=[Q(sum(sum(p)==0 for p in product((-1,1),repeat=a)),2**a)
             for a in range(1,5)]
    check(moments==[0,Q(1,2),0,Q(3,8)], 'general grid moments')
    # Coefficients in increasing order of z, X=1 and Y=z.
    target=[4-3,4-3,4-3,-3]
    poly=[1,2,3,0]
    check([x-y for x,y in zip(poly,[0]+poly[:-1])]==target, 'kinetic deficit')
    print('PASS 6x6 pair Fourier transform, 1296 coefficients, S0 <= 1/2, S0*S2 <= 1')

def constants():
    check(3<Q(7,4)**2 and 4*Q(7,5)<Q(5,2)**2, 'row and kinetic bounds')
    double=Q(18,4)+1
    channel=2*(Q(5,2)+2)
    bound=double+channel*Q(1,2)
    check(bound==10 and 8*bound==80,'spectral and shell constants')
    check((1+Q(322,1000))*Q(3,10**6)<Q(2,1000)**2,'amplitude test')
    print('PASS double commutator',double,'return cost',channel,
          'spectral numerator',bound,'linear shell constant',8*bound)

if __name__=='__main__':
    local()
    fourier()
    constants()
