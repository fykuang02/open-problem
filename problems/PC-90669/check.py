"""Exact small-interval checks, with SymPy."""
from sympy import Matrix, diag, Rational as Q, zeros
for n in range(5,8):
    size=2**n
    defects=[sum(((x>>j)&1)==((x>>(j+1))&1) for j in range(n-1))
             for x in range(size)]
    D=diag(*[Q(d,2) for d in defects])
    V=zeros(size)
    A=zeros(size)
    B=zeros(size)
    for x in range(size):
        for j in range(n-1):
            if ((x>>j)&3) not in (1,2):continue
            y=x^(3<<j)
            V[y,x]=Q(1,2)
            diff=D[y,y]-D[x,x]
            if diff:A[y,x]=Q(1,2)/diff
            else:B[y,x]=Q(1,2)
    assert A.T==-A and V+A*D-D*A==B
    assert all(sum(map(abs,B.row(i)))<=2*defects[i] for i in range(size))
    W=(A*(V+B)-(V+B)*A)/2
    vac=[i for i,d in enumerate(defects) if d==0]
    assert W.extract(vac,vac)==diag(*[-Q(n-3,4)-1]*2)
    print(n,'sites, vacuum second order',W[vac[0],vac[0]])
