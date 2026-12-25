"""Exact finite checks of the determinant, wall and path arguments."""
from fractions import Fraction as F
from itertools import product
from math import comb
from collections import defaultdict


def sign(i,j):
    return (-1)**bin(i&j).count("1")


# Output bits are adjacent XORs of independent biased bits.
# The Fourier coefficient of output mask u is the product of the
# corresponding latent biases. It factors over every empty output site.
n=8
m=n-2
N=1<<n
coeff=[F(1)]*N
for u in range(N):
    mask=u^(u<<1)
    for j in range(n+1):
        if mask>>j&1:
            coeff[u]*=F(j+1,j+3)


# Walsh coefficients of the determinant, by coverage status
all_terms=[F(0)]*N
survive=[F(0)]*N
interior=(N-1)^1^(N>>1)
for u,v in product(range(N),repeat=2):
    q=(u^v)&interior
    term=coeff[u]*coeff[v]*sign(v,1)*(sign(v,N>>1)-sign(u,N>>1))
    all_terms[q]+=term
    if ((u|v)&interior)==interior:
        survive[q]+=term
assert all_terms==survive and any(survive)
# Compare the unnormalized determinant to the projected sum pointwise.
f=[sum(sign(u,x)*coeff[u] for u in range(N)) for x in range(N)]
assert min(f)>0 and sum(f)==N
for y in range(0,N//2,2):
    a,b,c,d=[f[y^u] for u in (0,N//2,1,N//2+1)]
    D=a*d-b*c
    assert D==sum(sign(u,y)*z for u,z in enumerate(survive))
    beta=(a+b+c+d)/4
    delta=abs(D)/(8*beta**2)
    assert (beta*delta)**2<=abs(D)/16
print(n,'sites, nonzero XOR determinant and first-empty-block cancellation checked')


# Haar-twirled Pauli support chain. Each occupied gate outputs
# 10,01,11 with probabilities 1/5,1/5,3/5.
def evolve(v,pairs):
    for i in pairs:
        nxt=defaultdict(F)
        for mask,w in v.items():
            if not mask&(3<<i):
                nxt[mask]+=w
                continue
            for z,num in ((1,1),(2,1),(3,3)):
                nxt[(mask&~(3<<i))|(z<<i)]+=w*F(num,5)
        v=nxt
    return v


# Compare the reverse test to the swap expansion by every input support.
# For complete output pairing a fresh nonempty support hits the diagonal
# with probability one fifth. Reverse layer averaging hence replaces
# the initial 3^(-weight) test by one fifth on each nonempty pair.
def test_twirl(n,d):
    front={u:F(1,3**bin(u).count('1')) for u in range(1<<n)}
    swaps={sum(3<<(2*i) for i in range(n//2) if z>>i&1):F(4,5)**(n//2)
           for z in range(1<<(n//2))}
    for j in range(d):
        for i in range(j%2,n-1,2):
            front={u:(front[u] if not u&(3<<i) else
                       sum(k*front[(u&~(3<<i))|(z<<i)] for z,k in ((1,1),(2,1),(3,3)))/5)
                   for u in front}
            if j:
                new=defaultdict(F)
                for u,w in swaps.items():
                    if (u>>i)&3 in (0,3):
                        new[u]+=w
                    else:
                        new[u&~(3<<i)]+=F(2,5)*w
                        new[u|(3<<i)]+=F(2,5)*w
                swaps=new
        for u in front:
            assert front[u]==sum(w/2**bin(b).count('1') for b,w in swaps.items() if u&~b==0)
        for b,w in swaps.items():
            wall=bin((b^(b>>1))&((1<<(n-1))-1)).count('1')
            assert w<=F(4,5)**(j*wall)
    # Independent forward computation for three fixed input supports.
    for u in (1,6,13):
        r={u:F(1)}
        for j in reversed(range(d)):
            r=evolve(r,range(j%2,n-1,2))
        assert sum(w/F(3)**bin(a).count('1') for a,w in r.items())==front[u]


test_twirl(8,7)
print('reverse Pauli and swap tests agree on every 8-site support through 7 slices')
assert 8**8*3<2**8*7**7  # h2(1/8)+log2(3)/8 < 1
assert F(32769,10**11)*3**12 < F(1,4)
print('entropy and exponential-moment slack verified')
