"""Quadratic lift on finite support, plus a quantization check on two intervals."""
import numpy as np
from math import sqrt
p=1.5
a=sqrt(2)-1
intervals=[(0,a),(1,2-a)]
def cost(j):
    x=np.concatenate([np.linspace(l,h,j) for l,h in intervals])
    A=-0.5*np.abs(x[:,None]-x[None,:])**p
    B=np.repeat(np.eye(2),j,axis=1)
    T=np.block([[A,B.T],[B,np.zeros((2,2))]])
    sol=np.linalg.solve(T,np.r_[np.zeros(2*j),1,-1])[:2*j]
    assert np.max(abs(B@sol-[1,-1]))<1e-8
    return sol@A@sol
vals=[cost(j) for j in (3,5,9,17,33,65)]
assert all(0<y<=x+1e-7 for x,y in zip(vals,vals[1:]))
print('Nested atomic cost estimates',*[round(float(v),8) for v in vals])
for n in (7,12,41,99,239):
    k=round(n*a)
    var=sum((h-l)**p*m**(1-p)/((p+1)*(p+2)) for (l,h),m in zip(intervals,(k,n-k)))
    assert var<=n*(2/n)**p/2
    print('n',n,'normed cost factor %.9g'%((n*a-k)**2),'cell variance %.8g'%var)
