"""Test cyclic covariance, packet isometry and averaged signs on a small orbit."""
import cmath,itertools,math
n=9
s=(1,-1,1,1,-1,-1,-1,-1,1)
a=(2,-3,5,7,-11,13,17,-19,23)
def shift(x,k):return tuple(x[(j-k)%n] for j in range(n))
def f(x):
    scores=[sum(u*v for u,v in zip(a,shift(x,k))) for k in range(n)]
    return [min(1,max(0,z-max(scores[:k]+scores[k+1:]))/3) for k,z in enumerate(scores)]
orbit=[shift(s,k) for k in range(n)]
assert len(set(orbit))==n and sum(f(s))==1
A=list(itertools.product(range(3),range(3,6)))
for t in range(n):
    chi=cmath.exp(2j*math.pi*t/n)
    for I in A:
        v=[sum(chi**(-k)*f(x)[-k%n]*math.prod(x[(i+k)%n] for i in I) for k in range(n)) for x in orbit]
        assert abs(sum(abs(y)**2 for y in v)-n)<1e-9
        assert max(abs(v[(j-1)%n]-chi*v[j]) for j in range(n))<1e-9
for k in range(n):
    for bits in itertools.combinations(range(n),2):
        hits=sum(any((i+k)%n in bits for i in I) for I in A)
        assert hits*3<=len(bits)*len(A)
print('9 characters, 9 choices, equivariance and averaged two-bit bound passed')
