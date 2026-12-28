"""Exact direct series for periodic P and K, imposing mean(log P)=0.

The sine drive permits real arithmetic in the variable eta = -i/omega.
Matrices use coordinates (r_x,r_y,r_z,1). No commutator formula for K
from the manuscript is used in solving for the series.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial

I = tuple(tuple(Q(i == j) for j in range(4)) for i in range(4))


def add(a, b):
    return tuple(tuple(x+y for x, y in zip(u,v)) for u,v in zip(a,b))


def mul(a,b):
    return tuple(tuple(sum(x*y for x,y in zip(u,v)) for v in zip(*b)) for u in a)


def scale(a,t):
    return tuple(tuple(x*t for x in u) for u in a)


zero = scale(I,0)


def combine(*pairs):
    out = {}
    for polynomial, factor in pairs:
        for frequency, mat in polynomial.items():
            out[frequency] = add(out.get(frequency,zero),scale(mat,factor))
    return {m:A for m,A in out.items() if A != zero}


def times(A,B):
    out = {}
    for m,U in A.items():
        for n,V in B.items():
            out[m+n] = add(out.get(m+n,zero),mul(U,V))
    return out


def compositions(n):
    if not n:
        yield ()
    for k in range(1,n+1):
        for tail in compositions(n-k):
            yield (k,)+tail


def generator(a,b,h,N):
    D = ((-2*b*b,0,0,0),(0,-2*a*a,0,0),(0,0,-2*(a*a+b*b),4*a*b),(0,0,0,0))
    F = ((0,0,0,0),(0,0,-1,0),(0,1,0,0),(0,0,0,0))
    # epsilon h sin(theta) = eta h (z-z^{-1})/2.
    R = [{0:I}]
    for r in range(1,N+1):
        R.append(times(R[-1],{1:scale(F,Q(h,2*r)),-1:scale(F,Q(-h,2*r))}))
    L = []
    for r in range(N+1):
        L.append(combine(*[(times(times(R[u],{0:D}),R[r-u]),(-1)**(r-u))
                           for u in range(r+1)]))
    P,K = [{0:I}],[]
    for r in range(N+1):
        rhs = combine(*[(times(L[u],P[r-u]),1) for u in range(r+1)],
                      *[(times(P[r-u],K[u]),-1) for u in range(r)])
        K.append({0:rhs.get(0,zero)})
        if r==N:
            break
        # z d/dz P_{r+1} = [L P - P K]_r.
        ans = {k:scale(M,Q(1,k)) for k,M in rhs.items() if k}
        const = zero
        for partition in compositions(r+1):
            m = len(partition)
            if m<2:
                continue
            poly = {0:I}
            for k in partition:
                poly = times(poly,P[k])
            const = add(const,scale(poly.get(0,zero),Q((-1)**m,m)))
        ans[0]=const
        P.append(ans)
    assert all(K[r][0]==zero for r in (1,3,5))
    for k in range(0,N+1,2):
        M = scale(K[k][0],(-1)**(k//2))
        assert all(M[i][j]==0 for i,j in product(range(4),repeat=2)
                   if i!=j and (i,j)!=(2,3))
        tr = sum(M[j][j] for j in range(3))
        yield tuple((2*M[j][j]-tr)/4 for j in range(3))+(M[2][3]/4,)


def det(A,r):
    return sum(A[i][0]*A[r-i][1]-A[i][3]*A[r-i][3] for i in range(r+1))



def boundary():
    samples=[]
    for j in range(2,11):
        a,b,h=j*j-1,j*j+1,16*j*(j*j+1)
        C=list(generator(a,b,h,6))
        assert det(C,2)==0
        samples.append((Q(a*a,b*b),Q(det(C,3),b**16)))
    out=[Q(0)]*9
    for x,y in samples:
        p=[y]
        for u,v in samples:
            if x==u:continue
            p=[(a-u*b)/(x-u) for a,b in zip([0]+p,p+[0])]
        out=[a+b for a,b in zip(out,p)]
    print('boundary power coefficients', ' '.join(map(str,out)))
    return out

if __name__ == '__main__':
    count=0
    for a,b,h in product((1,2,3),(1,2,3),(1,7,40)):
        C=list(generator(a,b,h,6))
        assert C[0]==(a*a,b*b,0,a*b)
        assert C[1][2]==Q((b*h)**2,2)
        assert det(C,0)==det(C,1)==0
        prediction = a*a*b*b*(Q(h**4,32)+2*b*b*(a*a-b*b)*h*h)
        assert det(C,2)==prediction
        if (a,b,h) in [(1,2,1),(2,1,1),(1,2,40),(1,1,1)]:
            print('a,b,h',a,b,h,'xy determinant coefficient',det(C,2),
                  'small eigenvalue coefficient',det(C,2)/(a*a+b*b))
        count+=1
    print(count,'exact gauge and determinant tests passed.')

    target=(131,-65,6)
    poly=[sum(Q(256,3)*target[j]*m for j in range(3)
              for k,m in enumerate((1,-2,1)) if 1+j+k==i) for i in range(9)]
    assert boundary()==poly
    print('Sixth-order boundary identity proved by exact interpolation.')
