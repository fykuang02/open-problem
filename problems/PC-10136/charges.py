"""Exact sparse-integer checks for the periodic two-spin chain.
The common factor i is omitted from sine charges. No Jordan-Wigner or
change-of-variables assumption enters the computational check.
"""
import numpy as np
from scipy.sparse import coo_matrix


def ring(N):
    size=4**N
    cdim=2**N
    I=np.arange(size,dtype=np.int64)
    def diag(v):
        return op(I,v)
    def op(target,coeff):
        mat=coo_matrix((coeff,(target,I)),shape=(size,size),dtype=np.int64).tocsr()
        mat.eliminate_zeros()
        return mat
    def z(i):
        return 1-2*((I>>(i%N)) & 1)
    def b(i):
        return 1-2*((I>>(N+i%N)) & 1)
    def T(j,r):
        # Move a charge from j+r to j, requiring empty target and occupied source.
        y=I^(1<<j)^(1<<((j+r)%N))
        coeff=((1+z(j))//2)*((1-z(j+r))//2)
        for k in range(1,r):
            coeff *= z(j+k)
        for k in range(1,r+1):
            coeff *= b(j+k)
        return op(y,coeff)
    def Q(r):
        return sum(T(j,r) for j in range(N))
    def bath(j):
        y=I^(1<<(N+j))^(1<<(N+(j+1)%N))
        return op(y,z(j)*(2-3*b(j)*b(j+1)))+diag(5*b(j)*b(j+1)+7*b(j))
    def comm(A,B):
        D=A@B-B@A
        D.eliminate_zeros()
        return D
    def hs2(A):
        return int(A.multiply(A).sum())
    Hc=11*diag(sum((1-z(j))//2 for j in range(N)))-Q(1)-Q(1).T
    Hb=sum(bath(j) for j in range(N))
    V=sum(op(I^(1<<(j+N)),np.ones(size,dtype=np.int64)) for j in range(N))
    print("N",N,"dimension",size)
    for r in range(1,(N-1)//2+1):
        A=Q(r)
        for sign in (-1,1):
            B=A+sign*A.T
            n=hs2(B)
            assert n==N*size//2
            # Check the two pieces separately at each range.
            assert comm(Hc,B).nnz==0 and comm(Hb,B).nnz==0
            m=hs2(comm(V,B))
            assert m==4*r*n
            print("r",r,"sign",sign,"norm2",n,"both_commutators_zero",True,"perturbed_ratio",m//n)


if __name__=='__main__':
    for nsites in (5,6,7):
        ring(nsites)
