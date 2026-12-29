from math import isqrt
from random import Random
p=1000000007
def rank(a):
    piv={}
    for row in a:
        while any(row):
            j=next(i for i,x in enumerate(row) if x)
            if j not in piv:
                inv=pow(row[j],-1,p)
                piv[j]=[x*inv%p for x in row]
                break
            row=[(x-row[j]*y)%p for x,y in zip(row,piv[j])]
    return len(piv)
rng=Random(260129)
count=tied=0
for m in (16,17,19,22,24,29,32,40,41):
    z=[rng.randrange(p) for _ in range(m)]
    first=None
    seen=set()
    for r in range((79**2*m**2+9999)//10000,m**2):
        deficit=0
        for h in range(1,m//2+1):
            A=isqrt(r-h*h)
            B=isqrt(r-(m-h)**2) if r>=(m-h)**2 else -1
            q=range(A+1-m,m-A)
            n=range(-B,B+1)
            if (h,A,B) not in seen:
                seen.add((h,A,B))
                a=[[(h*j-(h-m)*i)*z[(j-i)%m]%p for i in q] for j in n]
                assert rank(a)==min(len(n),len(q))
            assert len(q)==2*m-2*A-1
            deficit+=(2-(2*h==m))*max(0,len(q)-len(n))
            tied+=int(len(n)==len(q))
            count+=1
        if deficit==0 and first is None:
            first=r
    assert first==(m-1)**2+1
assert tied==0
print("Sector ranks checked:",count,"including ties:",tied)
print("First stable squared radius matched on all nine sizes.")
