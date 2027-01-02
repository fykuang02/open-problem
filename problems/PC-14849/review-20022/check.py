"""Enumerate a signed tilt with free boundary on a 2 by 2 plaquette box."""
from itertools import product
from math import exp,fsum
E=[(i,i+k) for i in range(9) for k in (1,3)
   if (k==1 and i%3<2) or (k==3 and i<6)]
v=[1 if i%3<2 and j%3<2 and j<=5 else -1 for i,j in E]
def row(w):
    lab=list(range(9))
    for b,(i,j) in zip(w,E):
        if b:lab=[lab[i] if x==lab[j] else x for x in lab]
    return 2**sum(w)*4**len(set(lab)),sum(a*b for a,b in zip(w,v))
data=[row(x) for x in product([0,1],repeat=len(E))]
Z=sum(w for w,x in data)
mu=sum(w*x for w,x in data)/Z
var=fsum(w*(x-mu)**2/Z for w,x in data)
slope=fsum(w*abs(x-mu)/Z for w,x in data)/2
for t in (0.0001,-0.0001):
    Zt=fsum(w*exp(t*x) for w,x in data)
    tv=fsum(abs(w*exp(t*x)/Zt-w/Z) for w,x in data)/2
    assert abs(tv/abs(t)-slope)<0.001
    assert abs(fsum(w*exp(t*x)*(x-mu)/Zt for w,x in data)/t/var-1)<0.001
print('states',len(data),'TV slope',round(slope,8),'variance',round(var,8))
