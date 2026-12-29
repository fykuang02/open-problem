"""An independent integer check. Use the genuine s^(-1/2) at two exact square levels."""
import numpy as np
from itertools import product
from fractions import Fraction as F
from math import isqrt

def test(side,s):
    X=list(product(range(side),repeat=3))
    n=len(X)
    idx={x:i for i,x in enumerate(X)}
    E=[i for i,x in enumerate(X) if sum(min(a,side-a) for a in x)==1]
    plus=np.array([[idx[tuple((a+b)%side for a,b in zip(x,y))] for y in X] for x in X])
    minus=np.array([idx[tuple(-a%side for a in x)] for x in X])
    # G=N^-1*g. Assign 3/16 nearest, uniform tail with total s.
    N=16*(n-7)
    g=np.full(n,16*(s-1)-18,dtype=object)
    g[0]=N
    g[E]=3*(n-7)
    if not (g.sum()==s*N and np.min(g)>0): raise ArithmeticError("array test at source line 19")
    if not (N-g[-1]>6*(g[E[0]]-g[-1])>0): raise ArithmeticError("array test at source line 20")
    gg=g[plus] @ g
    C=gg[E[0]]
    if not (all(gg[E]==C)): raise ArithmeticError("array test at source line 23")
    M=N*N*s*s-C
    S=np.zeros((n,n),dtype=object)
    for h in E:
        shifted=g[plus[minus[h]]]
        P=g[:,None]*shifted+shifted[:,None]*g
        R=P.copy()
        np.fill_diagonal(R,0)
        S+=R
        W=R[np.arange(n),plus].sum(axis=1)
        if not (W[0]==0 and sum(W)==2*M): raise ArithmeticError("array test at source line 33")
        if not (np.all(W[1:]==gg[plus[h,1:]]+gg[plus[minus[h],1:]])): raise ArithmeticError("array test at source line 34")
        for row in [g,shifted]:
            # Centered test vector with many nonzero entries.
            c=np.arange(n)%3-1
            c*=row[0]
            c[0]-=int(c @ row)//int(row[0])
            if not (c @ row==0 and c @ R @ c==-np.diag(P) @ (c*c)<=0): raise ArithmeticError("array test at source line 40")
        for scale in [1,isqrt(s)]:
            V=np.zeros(n,dtype=object)
            V[0]=1; V[h]=-1
            L=int(V @ (scale*P-R) @ V)
            if not ((L<0)==(scale>1)): raise ArithmeticError("array test at source line 45")
            if not (L==2*(N*N+g[h]**2)-2*scale*(N-g[h])**2): raise ArithmeticError("array test at source line 46")
            if scale==1:
                if not (np.array_equal(P-R,np.diag(np.diag(P)))): raise ArithmeticError("array test at source line 48")
    # Forward identity via direct displacement counts and an independent convolution crosscheck.
    D=S[np.arange(n),plus].sum(axis=1)
    velocity=sum(gg[plus[h]] for h in E)
    velocity[0]=0
    if not (np.all(D==2*velocity)): raise ArithmeticError("array test at source line 53")
    if not (D.sum()==12*M): raise ArithmeticError("array test at source line 54")
    print('checked s',s,'side',side,'joint entries per root',n*n,'total mass after scaling',F(int(D.sum()),6*N*N*isqrt(s)))
for m in [(5,16),(7,36)]:test(*m)
