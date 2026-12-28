"""Exact polynomial checks for the shutter and the central gap calculation."""
from fractions import Fraction as Q
def mul(p,a,b):
    return [v*a+w*b for v,w in zip(p+[0],[0]+p)]
def H(z,u):
    x=[u*t for t in z]
    knots=sorted(set(j-t for t in x for j in range(4)))
    ans=Q(0)
    for l,r in zip(knots,knots[1:]):
        if l+min(x)<0 or r+max(x)>3:
            continue
        p=[Q(1)]
        for t in x:
            if r+t<=1:
                a,b=t,1
            else:
                a,b=(3-t)/2,-Q(1,2)
            for _ in (0,1):
                p=mul(p,a,b)
        ans+=sum(c*(r**j-l**j)/j for j,c in enumerate(p,1))
    return ans
def centered(z):
    avg=sum(z,Q(0))/len(z)
    return sum((t-avg)**3 for t in z)
for n in (3,5,7):
    z=[j*j for j in range(n)]
    # On a fixed knot ordering each integral has degree at most 2n+1.
    N=2*n+1
    scale=2048
    assert N*max(z)<scale
    coef=Q()
    for k in range(N+1):
        L=[Q(1)]
        for j in range(N+1):
            if j!=k:
                L=mul(L,Q(-j,k-j),Q(scale,k-j))
        coef+=L[3]*(H(z,Q(k,scale))-H(z,Q(-k,scale)))
    I=Q(6,2*n-2)
    assert coef==Q(n*n,6)*I*centered(z)
    print("order",n,"odd cubic coefficient",coef)
for n in range(3,24,2):
    for v in (1,3,6):
        l=2+Q(v,2)
        y=Q(v,2)
        a=[-(l+j*j) for j in range(n//2)]+[l+j for j in range(n//2)]
        b=Q(3,n)*(sum(t*t for t in a)-Q(2,n)*sum(a)**2)-Q((n-1)*(n-2),n*n)*y**2
        assert b>0
        assert (centered(a+[y])+centered([-t for t in a]+[y]))/2==-y*b
for a in range(1,20):
    for w in range(1,a+1):
        x,y=1,0
        for j in range(1,5):
            x,y=x*a-y*w,x*w+y*a
            assert y>0 or (j==4 and a==w and y==0)
print("Centered moments through order 23 and 190 frequency pairs passed.")
