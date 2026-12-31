from fractions import Fraction as F
from itertools import product
loss=0
for a,b,*rest in product(range(2),repeat=8):
    if not a and not b:
        loss+=2
    elif a!=b and (not any(rest[:3]) or not any(rest[3:])):
        loss+=1
D=F(loss,256)
H=[4-D,3+F(2,3)-F(1,2),3+F(3,7)]
assert D==F(79,128) and max(H)==F(24,7)
print("deficit",D,"boundary constants",*H)
print("lower correction / log(2)",2-max(H)/2)
print("bond excess coefficient / log(2)",max(H)/16-F(1,8))
