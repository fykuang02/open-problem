from fractions import Fraction as F
from itertools import combinations
from math import prod
def quantities(word,a,b):
    P=[a if i==0 else b for i in word]
    n=len(P)
    c=lambda x:(1+x*x)/(1-x*x)
    D=[(c(P[i-1])+c(P[i]))/(2*c(b)) for i in range(n)]
    U=[]
    for i in range(n):
        total=1+prod(P); x=y=1
        for j in range(n-1):
            x*=P[(i+j)%n]; y*=P[(i-j-1)%n]
            total+=x+y
        U.append(total/(1-prod(P)))
    G=sum(U)
    return U,G,sum(d*u*u for d,u in zip(D,U))/G
for p in (3,4,5):
    a=F(1,3); b=1-F(1,10**7)
    ref=[0]+[1]*(p-1)
    u,g0,t=quantities(ref,a,b)
    H=2*(F(p*(p-1),2)/(1-a)+p*p*a/(1-a)**2+p*p/(1-a)-p)
    gap=b**p*(1-a/b)**2
    D=max(u)-min(u)
    xi=2*min(u)-t-(D*D+2*D*H)/gap
    assert xi>0
    n=3*p
    cnt=0
    for weak in combinations(range(n),3):
        w=[int(i not in weak) for i in range(n)]
        B=sum(sum((w+w)[i:i+p])!=p-1 for i in range(n))
        U,G,T=quantities(w,a,b)
        assert G-3*g0>=gap*B
        assert T-t>=xi*gap*B/(3*g0+gap*B)
        assert (T==t)==(B==0)
        cnt+=1
    print("period",p,"positive margin %.6f, exact words"%float(xi),cnt)
