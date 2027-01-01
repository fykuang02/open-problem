from fractions import Fraction as Q
from itertools import product
# Complex disk examples with exact arithmetic in Q[i].
def mul(x,y):
    a,b=x;c,d=y
    return a*c-b*d,a*d+b*c
def sub(x,y):return x[0]-y[0],x[1]-y[1]
one=(1,0)
for r,s in product([(0,0),(-1,0),(0,1),(0,-1),(Q(3,5),Q(4,5))],repeat=2):
    for q in range(2,9):
        equal=(q-1+mul(r,s)[0],mul(r,s)[1])
        diff=(q-2+r[0]+s[0],r[1]+s[1])
        assert sub(equal,diff)==mul(sub(one,r),sub(one,s))
print("175 exact common-neighbor identities")
# Two distinct pairs can be charged at most degree minus one at a low vertex.
for h in range(3,10):
    for bits in product([0,1],repeat=h):
        for j in ([2] if h==3 else [2,3]):
            assert bits[0]*bits[1]+bits[2]*bits[j if j==3 else 0]<=max(0,sum(bits)-1)
print("shared/disjoint pair charge verified for h=3 through 9")
