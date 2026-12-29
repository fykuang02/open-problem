import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
g,d=2.,1.
star=8*g*(g-d)**2/(d*(2*g-d))
def sign(c,h):
    m=int(60/h)
    v=g/np.cosh(h*np.arange(-m,m+1))**2
    a=c/h**2
    val,w=eigh_tridiagonal(v-a,np.full(2*m,a/2),select="i",select_range=(2*m,2*m))
    return d-(v@w[:,0]**2)
err=1.
for delta in (.4,.2,.1,.05,.025):
    root=brentq(lambda c:sign(c,delta),star/2,2*star)
    print("width %.3f saddle c %.6f error %.6f"%(delta,root,abs(root-star)))
    assert abs(root-star)<err
    err=abs(root-star)
assert err<.001
print("limit %.8f"%star)
