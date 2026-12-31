from itertools import combinations
from fractions import Fraction as F

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
e=[F(1,5),F(2,3),F(4,5)]
b=[F(1,2),F(1,4),F(1,10)]
w=1/sum(v*v/(1-p) for v,p in zip(b,e))
def D(x):
    return [v*p+w*a*dot(b,x) for v,p,a in zip(x,e,b)]
u=[F(2),F(5),F(7)]
v=u
a=[]
for j in range(81):
    a.append(dot(v,u))
    v=D(v)
for j in range(40):
    for h in range(1,41):
        assert (a[j]-a[j+h])**2<=h*h*a[j]*(a[j]-2*a[j+1]+a[j+2])
count=0
for T in range(2,14):
    for k in range(1,T+1):
        B=tuple(i*T//k for i in range(k))
        good={tuple(sorted((x+j)%T for x in B)) for j in range(T)}
        for s in combinations(range(T),k):
            a=s+tuple(x+T for x in s)
            tests=[[a[i+d]-a[i] for i in range(k)] for d in range(1,k)]
            assert all(max(l)-min(l)<=1 for l in tests)==(s in good)
            count+=1
print("1600 moment inequalities and",count,"cyclic sets checked")
