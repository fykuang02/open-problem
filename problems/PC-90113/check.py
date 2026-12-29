"""Small exact closure checks and deterministic binomial asymptotics."""
from math import comb, sqrt
from statistics import NormalDist

def small(d):
    m=1<<(d-1)
    allbits=(1<<m)-1
    nb=[(1<<x) | sum(1<<(x^(1<<i)) for i in range(d-1)) for x in range(m)]
    def hood(a):
        r=0
        while a:
            u=a & -a
            r|=nb[u.bit_length()-1]
            a^=u
        return r
    best=[m+1]*(m+1)
    cnt=0
    for a in range(1<<m):
        b=allbits^hood(a)
        x=a.bit_count()
        s=m-x-b.bit_count()
        best[x]=min(best[x],s)
        if allbits^hood(b)!=a:
            continue
        cnt+=1
        # use *all* high degree vertices for a check of the residual budget
        S=[i for i in range(m) if 2*(nb[i]&b).bit_count() < d]
        T=[i for i in range(m) if 2*(nb[i]&a).bit_count() < d]
        assert len(S)+len(T)-m+s<=4*s
        assert sum(d-(nb[i]&a).bit_count() for i in range(m) if not (b>>i)&1)==d*s
    a=0
    for j,i in enumerate(sorted(range(m),key=lambda i:(i.bit_count(),-i)),1):
        a |= 1<<i
        assert hood(a).bit_count()-j==best[j]
    print('d',d,'maximal sets',cnt,'Harper and budget OK')

def asym(d):
    m=1<<(d-1)
    count=0
    w=1
    for j in range(d):
        count+=w
        w=w*(d-1-j)//(j+1)
        if 5*count>m:
            print('d',d,'r',j,'density',round(count/m,7),'boundary scaled',round(sqrt(d)*(comb(d-1,j+1)/m),7))
            return
for d in range(2,6):
    small(d)
g=NormalDist()
print('target 2 phi(Phi^-1(0.2))',round(2*g.pdf(g.inv_cdf(.2)),9))
for d in [64,256,1024,4096,16384]:
    asym(d)
