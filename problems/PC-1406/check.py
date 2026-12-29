"""Coarse inequalities and an exact tiny model with multiple checks per sheet."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
assert F(3,2)**80 > 2**32
t=1-F(1,2**12)
assert (1+t)/(1-t) < 2**13
assert 2*(32+13) < 4096-4000
assert (4096-2)//16 > 45
assert 32*3//4-13 == 11
assert F(4,2**4000)*2*2 == F(1,2**3996)
# Polynomial factors in counts bounded by first value and a geometric tail.
r=F(4*2**24,2**4000)
assert 625*r**4/(1-2*r) < F(1,1000)
assert (1-t)/(1+t) < F(1,2**12)
assert F(1000,999)*F(1,2**12) < F(1,2**11)
for d in range(4,32):
    assert (4*d+9)**2*4**d <= 2**(8*d)
    assert (128*(d+1)**2)**5*16*4**d <= 2**(32*d)
print('ordered row advantage and all contour margins: OK')
# Toy low-T torus L=4, restrict to plus and disjoint, nonadjacent one-spin holes.
# Exact likelihood comparison via summation over common switch configurations.
L=4
m=0
W=defaultdict(int)
for bits in range(2**(L*L)):
    if bits.bit_count()>3:continue
    holes=[divmod(i,L) for i in range(L*L) if bits>>i&1]
    if any(max(min(abs(x-u),L-abs(x-u)),min(abs(y-v),L-abs(y-v)))<=1
           for (x,y) in holes for (u,v) in holes if (x,y)!=(u,v)):continue
    g=tuple(int((x,0) not in holes) for x in range(L))
    W[g]+=F(4**sum(y==2 for x,y in holes),2**(64*len(holes)))
def Z(s):
    total=0
    for g,a in W.items():
        for x,y in zip(g,s):a*=1+t*x*y
        total+=a
    return total
Zs={s:Z(s) for s in product([1,-1],repeat=L)}
for s,q in Zs.items():
    ix=[j for j,x in enumerate(s) if x==1]
    for sub in product([0,1],repeat=len(ix)):
        p=list(s)
        for j,h in zip(ix,sub):
            if h:p[j]=-1
        assert Zs[tuple(p)] <= q*F(1,2**11)**sum(sub)
        m+=1
print('toy conditional sign comparisons:',m,'patterns:',len(W))

# Four quantum data bits, three checks per type sharing a correlated pair
# of controls. Test CSS marginal entropy on every partial data/flag cut.
import numpy as np
from math import log
def marginal_weights():
    ans={}
    for g in range(4):
        for x in range(16):
            val=5 if g in (0,3) else 1
            for mask,ctrl in [(3,1),(12,2),(15,1)]:
                val*=5 + 3*(-1)**((mask&x).bit_count())*bool(g&ctrl)
            ans[g,x]=val
    return ans
W=marginal_weights()
h=np.array([[(-1)**((i&j).bit_count()) for j in range(16)] for i in range(16)])/4
blocks={}
for a,b in product(range(4),repeat=2):
    x=h@np.diag([W[a,j] for j in range(16)])@h
    z=np.diag([W[b,j] for j in range(16)])
    assert np.array_equal(x@z,z@x)
    blocks[a,b]=x@z
def entropy(vals):
    p=np.array(list(vals),float)
    assert min(p)>0
    p=p/sum(p)
    return -sum(p*np.log(p))
def marginal_entropy(mask,ctrl):
    v=defaultdict(int)
    for (g,j),p in W.items():v[g&ctrl,j&mask]+=p
    return entropy(v.values())
def subsets(m):return [j for j in range(16) if j&m==j]
for mask in range(16):
    J=subsets(mask)
    out={}
    for k,mat in blocks.items():
        out[k]=sum(mat[np.ix_([i|v for i in J],[i|v for i in J])] for v in subsets(mask^15))
    for a,b in product(range(4),repeat=2):
        reduced=defaultdict(int)
        for (i,j),mat in out.items():reduced[i&a,j&b]+=mat
        H=entropy(x for mat in reduced.values() for x in np.linalg.eigvalsh(mat))
        pred=marginal_entropy(mask,a)+marginal_entropy(mask,b)-mask.bit_count()*log(2)
        assert abs(H-pred)<1.e-11
print('dependent-control quantum entropy checks:',16*4*4)
