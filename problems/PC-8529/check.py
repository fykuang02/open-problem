# Local pivotal sign reversal in a seven-site triangular wheel.
from itertools import product
from fractions import Fraction as Q
def crossing(s, targets):
    active=set(i for i in range(6) if i in targets[0] and s[i]==1)
    if active and s[6]==1:active={i for i in range(6) if s[i]==1}
    for _ in range(6):
        active|={j for i in active for j in ((i-1)%6,(i+1)%6) if s[j]==1}
    return bool(active & targets[1])
def test(s):return crossing(s,({0,1},{3,4}))
def dual(s):return crossing(s,({1,2,3},{4,5,0}))
def moment(f):
    z=a=0
    for s in product((-1,1),repeat=6):
        p=f(s+(1,));q=f(s+(-1,))
        z+=s[0]*(p-q);a+=int(p!=q)
    return Q(z,128),Q(a,64)
for s in product((-1,1),repeat=7):
    assert test(s)!=dual(tuple(-t for t in s))
a,b=moment(test),moment(dual)
assert a[0]==-b[0] and a[1]==b[1]
print(a,b)
assert Q(1,4)+Q(1,50)-Q(3,10)*Q(96,100)<0
print('strip exponent',Q(1,4)+Q(1,50)-Q(3,10)*Q(96,100))
