"""Exact weighted Pauli counts for small Clifford Trotter circuits."""
from itertools import product
from fractions import Fraction as F
for n in (4,6,8):
    def layer(x,z,j):
        # A pi/4 ZZ rotation on bond j,j+1 (signs dropped)
        i=(j+1)%n
        v=((x>>i)^(x>>j))&1
        return x,z^(v<<i)^(v<<j)
    for steps in (1,2,5):
        norm=first=0
        distrib={}
        for x,z in product(range(1<<n),repeat=2):
            start=(x|z).bit_count()
            v=0
            for _ in range(steps):
                for parity in (0,1):
                    for j in range(parity,n,2):
                        x,z=layer(x,z,j)
                        v+=((x|z)>>j)&1
                        v+=((x|z)>>((j+1)%n))&1
                # pi/4 X then pi/4 Z
                x^=z
                z^=x
            w=3**(2*n-start-(x|z).bit_count())
            norm+=w
            first+=start*w
            distrib[v]=distrib.get(v,0)+w
        assert 4*first==n*norm
        r=1-F(4,3*n)
        bound=sum(w*r**v for v,w in distrib.items())/norm
        print(n,steps,'mean input weight',F(first,norm),'uncentered ratio',round(float(bound),6))
    # X rotations through pi/2 are Pauli and drop out of support propagation.
    for j in range(n):
        near=sum(1<<((j+d)%n) for d in [-1,0,1])
        for x,z in [(1<<j,0),(0,1<<j),(1<<j,1<<j)]:
            for _ in range(19):
                for parity in (0,1):
                    for i in range(parity,n,2):x,z=layer(x,z,i)
                    assert not ((x|z)&~near)
                z^=x
    print('bounded support check passed for ring',n)

# Non-Clifford test: independent Pauli conjugation vs the dyad sector sum.
from math import cos,sin
from collections import defaultdict
def pauli(n,s,theta,l):
    total=0.
    for x,z in product(range(1<<n),repeat=2):
        move={z:1.}
        noisy=move.copy()
        for k in range(2*s):
            for i in range(k%2,n,2):
                mask=(1<<i)|(1<<((i+1)%n))
                if (x&mask).bit_count()!=1:continue
                # X^x Z^z (without Hermitian phases) anticommutes with this ZZ.
                for arr in (move,noisy):
                    new=defaultdict(complex)
                    for z1,v in arr.items():
                        new[z1]+=v*cos(2*theta)
                        new[z1^mask]+=1j*v*sin(2*theta)
                    arr.clear()
                    arr.update(new)
            noisy={z1:v*l**((x|z1).bit_count()) for z1,v in noisy.items()}
        total+=sum((v.conjugate()*noisy[z1]).real/3**((x|z1).bit_count()+(x|z).bit_count())
                   for z1,v in move.items())
    return total

def dyad(n,s,theta,l):
    a=l**(2*s)
    weight=0.
    for mask in range(1<<n):
        J=[i for i in range(n) if mask>>i&1]
        for sig in product([-1,1],repeat=len(J)):
            signs=dict(zip(J,sig))
            w=(a/9)**len(J)
            for i in range(n):
                if i in signs:continue
                phi=[2*theta*signs.get((i+(-1 if (i-k)%2 else 1))%n,0)
                     for k in range(2*s)]
                hist={(1,0.):1.}
                for f in phi:
                    nxt=defaultdict(float)
                    for (spin,b),p in hist.items():
                        for diff in (-1,1):
                            nxt[spin*diff,b+spin*f]+=p*(1+diff*l)/2
                    hist=nxt
                A=sum(phi)
                w*=sum(p*((10*cos(A)*cos(B)+6*sin(A)*sin(B))/9 if spin==1 else
                          8*cos(A)*cos(B)/9) for (spin,B),p in hist.items())
            weight+=w
    return weight

for n,s in [(4,1),(4,4),(6,2)]:
    for theta,l in [(.19,1.),(.39,.92),(.73,.66),(.31,.4)]:
        lhs=pauli(n,s,theta,l)
        rhs=dyad(n,s,theta,l)
        assert abs(lhs-rhs)<1e-9 and lhs>1
        assert lhs<=(1+l**(2*s)/3)**n+1e-9
        print('dyad check',n,s,theta,l,round(lhs,8))

# Split between the direct local positivity and the partition-ratio estimate.
a=F(8,25)
rho=F(3,5)
assert 4*a*a*rho>(1-a*(1+rho))**2
w0=1+a/9
v=2*a*w0/9
assert 2*w0**4*((1-2*v)**(-2)-1)<F(9,10)
print('deletion ratio bound',float(2*w0**4*((1-2*v)**(-2)-1)))
