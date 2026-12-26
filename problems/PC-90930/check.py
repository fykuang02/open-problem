from math import sin, cos, log, pi, exp, factorial, ceil
import numpy as np
from scipy.special import sici
from scipy.integrate import quad
from itertools import product

L=4096
loss=2*(1.5+log(L))/(pi*L)
assert 4*loss < .01
print('twice-shifted absolute row error bound %.8f' % (4*loss))
def primitive(t):
    # Integral_0^t (t-s) sinc(s)^2/pi ds, extended evenly.
    t=abs(t)
    if t==0:return 0.
    si,ci=sici(2*t)
    return (t*si-sin(t)**2-.5*(np.euler_gamma+log(2*t)-ci))/pi

def mass(k,L):
    t=k*L
    return (primitive(t-L)+primitive(t+L)-2*primitive(t))/L
for k in (0,1,2):
    f=lambda s:(1-abs(s/5))*np.sinc((5*k+s)/pi)**2/pi
    assert abs(quad(f,-5,5,points=[0])[0]-mass(k,5))<1e-12
for m in (4,8,32):
    a=np.arange(2*m)
    W=np.array([mass(i,L)+.5*(mass(i+m,L)+mass(i-m,L)) for i in range(2*m)])
    W=W[abs(a[:,None]-a)]
    B=np.eye(2*m)+.5*(np.eye(2*m,k=m)+np.eye(2*m,k=-m))
    err=np.linalg.norm(W-B,np.inf)
    assert err<=4*loss and np.linalg.eigvalsh(W)[0]>.49
    print('cells',m,'error %.8f'%err,'min-eigenvalue %.7f'%np.linalg.eigvalsh(W)[0])
    if m<=8:
        U=np.array(list(product([-1,1],repeat=m)))
        X=U@W[:m,:m]@U.T
        Y=U@W[:m,m:]@U.T
        K=np.exp(-(np.diag(X)[:,None]+np.diag(X)[None,:]-2*Y)/(2*m))
        sep=(K.diagonal()[:,None]-K)[U@U.T<=m/2].min()
        assert sep>.02
        print('minimum row witness %.7f'%sep)
assert exp(-2)*(.25-.02)>.03
print('packing contrast bound above 0.03')
