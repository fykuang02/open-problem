"""Critical Fourier window and folded-pulse identity. Requires NumPy."""
import numpy as np
from math import pi
a=pi/2
for tau in (.04,.08,.12):
    j=np.arange(100,16001)
    t=pi*np.sqrt(2*j-1)-(j-1)*pi/2
    j=j[abs(np.cos(t))<=tau]
    q=np.rint(2*np.sqrt(2*j-1)).astype(int)
    assert np.all((q-j)%2==0)
    # Sparse numerical sample keeping both sign branches.
    take=q<81
    j,q=j[take],q[take]
    rows=j[j%2==0]
    cols=j[j%2!=0]
    rows=np.r_[rows,-rows]
    cols=np.r_[cols,-cols]
    C=1./(rows[:,None]-cols)
    assert (rows[:,None]-cols!=0).all()
    d=max(np.linalg.svd(C,compute_uv=False))
    assert d<a
    r=q[j%2==0]
    s=q[j%2==1]
    E=C[:len(r),:len(s)]-8./(r[:,None]**2-s**2)
    print("tau %.2f, rows %d, least Gram eigenvalue %.6f, error norm %.6f" %
          (tau,2*len(j),a-d,np.linalg.norm(E,2)))
# The mixed derivative kernel uses both time orders, with integer frequencies.
def I(l,s,t,r=0):
    if l==0:return t-s
    return (np.exp(2j*l*(t-r))-np.exp(2j*l*(s-r)))/(2j*l)
def pulse(l,s,t):
    return sum(sign*I(l,max(s,b),min(t,b+a)) for sign,b in [(1,0),(-1,pi)]
               if min(t,b+a)>max(s,b))
def A(l,t):return I(l,t,a,t)-I(l,0,t,t)
count=0
for j in [4,17,38]:
    for k in [0,3,4,17,38]:
        for t in [.1,.6,1.49]:
            l=j-k
            total=sum(sign*(np.exp(2j*k*u)*pulse(l,u,pi+a)+np.exp(2j*l*u)*pulse(k,0,u))
                      for u,sign in [(t,1.),(pi+t,-1.)])
            assert abs(total-np.exp(2j*j*t)*(A(l,t)-A(k,t)))<5e-13
            count+=1
print("mixed time-order identities",count)
