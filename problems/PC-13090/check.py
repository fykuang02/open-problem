"""Exact spanning tests over Q. Requires sympy."""
from sympy import Matrix,eye,zeros

def columns(A): return A.reshape(A.rows**2,1)
def rank_sequence(S,K):
    D=S[0].rows
    V=[eye(D)]
    ranks=[1]
    for _ in range(K):
        factors=[c@a for c in V for a in S]
        pivots=Matrix.hstack(*map(columns,factors)).rref()[1]
        V=[factors[i] for i in pivots]
        ranks.append(len(V))
        if len(V)==D**2:break
    return ranks

for D in range(2,7):
    R=zeros(D);R[0,-1]=1
    A=zeros(D)
    for i in range(D-1):A[i+1,i]=1
    A[1,-1]=1
    # No immediate branching. The singular companion has polynomial z^D-z.
    assert all((R*(A**i)*R).is_zero_matrix for i in range(D-1))
    assert R*(A**(D-1))*R==R
    K=D*D-D+1
    v=rank_sequence([A,R],K)
    print('D',D,'length',len(v)-1,'last ranks',v[-3:])
    assert v[-1]==D**2 and len(v)<=K+1
    assert all(1+D*(D-1)//(m+1)<=K-D*m for m in range(D-1))
    # Removing the z term leaves a periodic pair.
    A[1,-1]=0
    periodic=rank_sequence([A,R],K)
    assert periodic[-1]<D**2
D=5
A=zeros(D)
for i in range(D-1):A[i+1,i]=1
A[2,-1]=2;A[3,-1]=1
R=zeros(D);R[0,-1]=1
v=rank_sequence([A,R],D*D-D+1)
print('mixed recurrence D=5 length',len(v)-1)
assert v[-1]==D*D

# The scalar D-th-power pencil with a traceless shifted perturbation.
from sympy import symbols
z,t,r=symbols('z t r')
for D in range(3,7):
    A=zeros(D)
    for j in range(D):A[(j+1)%D,j]=1
    R=zeros(D);R[0,D-1]=1
    T=zeros(D);T[0,D-2]=1;T[1,D-1]=-1
    assert (A+t*T+r*R).charpoly(z).as_expr().expand()==z**D-1-r
    v=rank_sequence([A,R,T],D*D-D+1)
    assert v[-1]==D*D
    print('scalar pencil D',D,'length',len(v)-1)
