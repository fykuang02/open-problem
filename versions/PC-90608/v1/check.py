"""Exact sign-walk and discrete Green-function identities on small paths."""
from fractions import Fraction as Q
from itertools import product


def sign_values(sign):
    # For the trial value h1, the right boundary is affine in h1.
    def run(h1):
        h=[1,h1]
        for v in sign:
            h.append(2*v*h[-1]-h[-2])
        return h
    a,b=run(0)[-1],run(1)[-1]
    h=run(Q(1-a,b-a))
    assert h[-1]==1
    return list(map(Q,h))


def sign_check(m):
    best=Q(0)
    for sign in product((-1,1),repeat=m-1):
        if all(x==1 for x in sign):
            continue
        h=sign_values(sign)
        best=max(best,abs(sum(h)/(m+1)))
        for i in range(1,m):
            assert 2*abs(h[i])<=abs(h[i-1])+abs(h[i+1])
        for i in range(2,m-1):
            if sign[i-1]!=sign[i]:
                assert 2*abs(h[i])<=max(abs(h[i-2]),abs(h[i+2]))
    assert best<=Q(3,5)
    return best


def check_green(m):
    x=range(1,m)
    for y in x:
        G=[Q(2*min(z,y)*(m-max(z,y)),m) for z in range(m+1)]
        assert all(2*G[z]-G[z-1]-G[z+1]==2*(z==y) for z in x)
    # Telescoping reconstruction of H from corrected flux.
    H=[k*(m-k)*(1+k%3) for k in range(m+1)]
    F=[Q(H[i]-H[i+1],2) for i in range(m)]
    for j in x:
        assert Q(H[j],2)==Q(j*(m-j),m)*(sum(F[j:])/(m-j)-sum(F[:j])/j)


if __name__=="__main__":
    for m in range(2,13):
        check_green(m)
        print("m",m,"nontrivial signs",2**(m-1)-1,"max modulus",sign_check(m))
