"""Finite law by two independent recursions, using Python and SymPy."""
from fractions import Fraction as F
from math import comb
from sympy import Matrix, Rational

def levels(n,lam,top_only=False):
    # f_k(i)=P(maximum<k | X_0=i)
    s=[F(1)]*(n+1);out=[F(1)]
    for k in range(n,n-2 if top_only else 0,-1):
        a,b=[],[]
        for i in range(k):
            den=n+lam-(i*a[-1] if i else 0)
            a.append(F(n-i)/den)
            b.append((lam*s[i]+(i*b[-1] if i else 0))/den)
        s=[F(0)]*(n+1)
        for i in reversed(range(k)):s[i]=b[i]+a[i]*s[i+1]
        out.append(sum(comb(n,i)*s[i] for i in range(n+1))/2**n)
    cdf=list(reversed(out+[F(0)]))
    return [y-x for x,y in zip(cdf,cdf[1:])]

def drives(n,lam):
    # (bits set, undelivered queue length) at positive queue, plus transition to zero.
    states=[(i,u) for i in range(n+1) for u in range(1,n+2-i)]
    idx={s:k for k,s in enumerate(states)}
    M=Matrix.eye(len(states));B=Matrix.zeros(len(states),n+1)
    for k,(i,u) in enumerate(states):
        for j,v,mass in [(i+1,u-1,n-i),(i-1,u+1,i),(i,u-1,lam)]:
            if not mass:continue
            prob=Rational(mass)/Rational(n+lam)
            if v:M[k,idx[j,v]]-=prob
            else:B[k,j]+=prob
    T=M.inv()*B
    P=Matrix.zeros(n+1)
    for i in range(n+1):
        if i<n:P[i,i+1]=Rational(n-i,n)
        if i:P[i,:]+=Rational(i,n)*T[idx[i-1,2],:]
    v=(P.T-Matrix.eye(n+1)).nullspace()[0]
    return [F(x/sum(v)) for x in v]
for n in range(1,6):
    for lam in [F(1,2),F(1),F(2)]:
        v=levels(n,lam)
        assert v==drives(n,lam) and sum(v)==1
print("15 exact drive-epoch laws agree")
for n in (8,16,32,64):
    y=levels(n,F(n,2**n),top_only=True)
    print("n",n,"lambda=n/2^n, P(n), P(n-1), residual",*(round(float(x),8) for x in [y[-1],y[-2],1-y[-1]-y[-2]]))
