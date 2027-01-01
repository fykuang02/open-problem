"""Radial trial and discrete Euler-identity diagnostic."""
import numpy as np
from math import pi,gamma
for nu in (0.58,0.75,0.92):
    A=gamma(nu)
    angle=pi/nu
    upper=(A*nu)**2*(angle*(1-nu)/2+2*(1-2/nu+1/(2*nu-1)))
    assert upper>0
    print("nu",nu,"J_infinity radial upper bound",round(upper,9))
    for R in (16,64,256):
        n,m=16,8
        size=n*(m+1)
        K=np.zeros((size,size))
        B=np.zeros(size)
        f=np.zeros(size)
        def node(i,j): return i*(m+1)+j
        def connect(k,l,w):
            K[k,k]+=w
            K[l,l]+=w
            K[k,l]-=w
            K[l,k]-=w
        for i in range(n):
            for j in range(m+1):
                k=node(i,j)
                if i: connect(k,node(i-1,j),(i+0.5)*angle/m)
                if j: connect(k,node(i,j-1),m/(angle*(i+1)))
                if j in (0,m):
                    B[k]=R/n
                    f[k]=nu*((i+1)/n)**(nu-1)
        L=np.zeros(size)
        L[-m-1:]=A*nu+np.sin(np.arange(m+1)*pi/m)
        Z=L.copy()
        free=slice(0,size-m-1)
        Z[free]=np.linalg.solve((K+np.diag(B))[free,free],(B*A*f-K@L)[free])
        J=Z@K@Z+B@((Z-A*f)**2)
        lhs=A*(B*f)@(A*f-Z)
        rhs=J-Z@K@L-(B*(Z-A*f))@L
        print("R",R,"identity residual",f"{abs(lhs-rhs):.2g}")
        assert abs(lhs-rhs)<1.e-9
        assert abs((R**(nu-1))**2*J-J/R**(2-2*nu))<1e-10
