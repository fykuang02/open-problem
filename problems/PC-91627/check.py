from itertools import product
from math import sqrt
p=(sqrt(5)-1)/2
b=1-p
z=4*p*p
def gate(x):return x[0]*x[1] or x[2]*x[3]
a=m=s=0
for x in product((0,1),repeat=4):
 if not gate(x):continue
 w=p**sum(x)*b**(4-sum(x))
 rate=b/z*sum(not gate(x[:i]+(0,)+x[i+1:]) for i in range(4))
 a+=w;m+=w*rate;s+=w*rate**2
assert abs(a-p)+abs(m-p*b)<1e-12
assert s/p-(m/p)**2>0
assert z<2 and 2<z*z
print('open mass, exit mean, spectral variance',*(round(v,12) for v in (a,m/p,s/p-(m/p)**2)))
print('new and previous depth bases',round(1/z,12),round(2/z**2,12))
