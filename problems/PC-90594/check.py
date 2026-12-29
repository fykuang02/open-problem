from math import factorial
from fractions import Fraction as F
def J(s):return F(factorial(s)**2,factorial(2*s+1))
def entry(i,j):
 p,m = i
 q,n = j
 s = m+n
 I=J(s)
 U=J(s-1)-4*I
 W=J(s-2)-6*J(s-1)+8*I
 N=I/(p+q+2)
 L=J(s-1)/(2*(p+q+1))
 h,k=p+F(1,2),q+F(1,2)
 M=(2*p*q*I+(p*n+q*m)*U+m*n*W)/(p+q)
 M+=(2*h*k*I-h*(2*q*I+n*U)-k*(2*p*I+m*U))/(p+q+2)
 return N,L,M

from math import comb
inds=[(p,m) for p in range(1,5) for m in range(1,4)]
def test(A,weights,R,target):
    N,L,M=[sum(weights[i]*weights[j]*entry(a,b)[k] for i,a in enumerate(inds)
               for j,b in enumerate(inds)) for k in range(3)]
    assert N>0
    M,L=M/N,L/N
    def poly(t):
        u=(97+3*t)/100
        d=1-t+t*u
        return 2*R*u*d*(target*d-A*R*t-L*t*u-M/R*(1-t)*u)-(1-t)**2*(u+F(3,100)*t*(1-t))**2
    # Recover degree <= 6 in the Bernstein basis by exact elimination.
    rows=[]
    for j in range(7):
        t=F(j,6)
        rows.append([comb(6,i)*t**i*(1-t)**(6-i) for i in range(7)]+[poly(t)])
    for j in range(7):
        piv=rows[j][j]
        rows[j]=[x/piv for x in rows[j]]
        for k in range(7):
            if k!=j:
                rows[k]=[x-rows[k][j]*y for x,y in zip(rows[k],rows[j])]
    def certify(v,depth=0):
        if min(v)>0:
            return depth
        assert depth<20
        levels=[v]
        for _ in range(6):
            w=levels[-1]
            levels.append([(a+b)/2 for a,b in zip(w,w[1:])])
        return max(certify([x[0] for x in levels],depth+1),
                   certify([x[-1] for x in levels[::-1]],depth+1))
    depth=certify([r[-1] for r in rows])
    print('A',A,'M',M,'L',L,'proved threshold',target,'Bernstein depth',depth)
test(F(7,3),[-2,8,-8,56,-109,137,-49,431,-642,15,-317,1000],F('2.1334'),F('7.758'))
test(F(33,50),[-1,8,-10,43,-107,163,-35,403,-696,11,-297,1000],F('3.3483'),F('4.955'))
