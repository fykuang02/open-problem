from fractions import Fraction as F
from math import exp
def moment(j,N):
    return F(j*(j+1)*(j+2),(N+1)*(N+2)*(N+3))
count=0
for N in (3,5,19,100):
    for j in range(1,N):
        assert moment(j+1,N)/(j+1)==F((j+2)*(j+3),(N+1)*(N+2)*(N+3))
        count+=1
print(count,"uniform-spacing identities passed")
a,b=1.,2.
for i in range(60):
    y=(a+b)/2
    if 2*(1-exp(-y))>y:a=y
    else:b=y
assert exp(y)-1>3
print("limiting rate %.10f coefficient %.10f"%(2*y,2*y-y*y))
