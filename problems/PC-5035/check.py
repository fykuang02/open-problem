"""Compare the actual single-particle exponential to the signed mirror law."""
from itertools import product
from math import sqrt, pi
def times(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]

for m in (2,3,4,5):
    n=2*m
    I=[[int(i==j) for j in range(n)] for i in range(n)]
    H=[[0.0]*n for _ in range(n)]
    for j in range(1,n):
        H[j-1][j]=H[j][j-1]=sqrt(j*(n-j))/n
    H[m-1][m-1]=H[m-1][m]=H[m][m-1]=1/sqrt(8)
    H[m][m]=-1/sqrt(8)
    # Evaluate the exponential by scaling and squaring.
    X=[[h*(-1j*pi*n/64) for h in row] for row in H]
    E=I
    for j in range(28,0,-1):
        M=times(X,E)
        E=[[I[k][l]+M[k][l]/j for l in range(n)] for k in range(n)]
    for _ in range(5):
        E=times(E,E)
    for i,j in product(range(n),repeat=2):
        a=1 if i+j==n-1 else ((1 if i<m else -1) if i==j else 0)
        assert abs(E[i][j]-(-1j)**(n-1)*a/sqrt(2))<1e-12
    freq={}
    for signs in product((1,-1),repeat=n-1):
        prefix=[1]
        for s in signs:
            prefix.append(prefix[-1]*s)
        residuals=[]
        for j in range(m):
            k=n-1-j
            value=sum((E[k][l].conjugate()*E[k][l]*prefix[l]*prefix[k]).real for l in range(m))
            assert abs(2*value-prefix[j]*prefix[k])<1e-12
            residuals.append(round(2*value))
        key=tuple(residuals)
        freq[key]=freq.get(key,0)+1
    assert len(freq)==2**m and set(freq.values())=={2**(m-1)}
    print("sites",n,"distinct readout patterns",len(freq),"multiplicity",2**(m-1))
