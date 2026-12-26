from decimal import Decimal as D, getcontext
getcontext().prec=110
for n in (3,5,8,12,20,32):
    p=D(4)**(-n)
    def rate(q):
        a,b=D(0),2*q
        def root(x):return 1-(-x).exp()-q*((n-1)*x).exp()
        assert root(a)<0<root(b)
        for i in range(280):
            x=(a+b)/2
            if root(x)<0:a=x
            else:b=x
        return (a+b)/2
    rem=rate(2*p)-2*rate(p)-(2*n-1)*p*p/(1-p)**2
    v=rem/p**3
    target=9*n*n-13*n+4
    print("n",n,"observed %.9f leading %.9f ratio %.9f"%(v,target,v/target))
    assert abs(v-target)<200*n**3*p
# Exhaust a finite prefix independently of the recurrence
from itertools import product
for m in (1,2):
    n=3
    counts=[1,4,16]
    for k in range(3,9):
        good=sum(not any(w[i] in range(1,m+1) and w[i+1:i+3]==(0,0) for i in range(k-2))
                 for w in product(range(4),repeat=k))
        assert good==4*counts[-1]-m*counts[-n]
        counts.append(good)
    print("words",m,"counts",counts)
