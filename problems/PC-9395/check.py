"""Layer and column transforms, sharp cyclic constant, quantum exchange weights."""
import numpy as np
from scipy.special import zeta,k0
from math import pi
from itertools import product
norm=np.linalg.norm
a=1.5
zero=4*zeta(a,1)*(zeta(a,.25)-zeta(a,.75))/4**a
def layer(ud,zz):
    base=zero*(2**(-.5)-1 if ud else 1)
    hz=np.arange(-10,11)
    k=(2*hz+ud)*pi
    r=np.hypot.outer(k,k)
    r=r[r>0]
    return base-4*pi*np.sum(r/(((-1)**zz)*np.exp(r)-1))
def column(ud,zz):
    base=zeta(3.,1)*(3 if zz else -4)
    r=np.arange(-15,16)
    x,y=np.meshgrid(r,r)
    s=np.hypot(x,y)
    out=base
    for h in range(-8,9):
        t=abs((2*h+zz)*pi)
        if t>0:
            w=s>0
            out+=2*t*t*np.sum((-1.)**(ud*(x+y)[w])*k0(t*s[w]))
    return out
for u,z in [(1,0),(0,1),(1,1)]:
    A,B=layer(u,z),column(u,z)
    print('k/pi',u,u,z,'layer',round(A,9),'column',round(B,9))
    assert abs(A-B)<1.e-10
    if u==z:
        assert abs(A)<1.e-11

rng=np.random.default_rng(329891)
for q in [5,6,7,10,14,23,80]:
    def test(X):
        a=X.conj()*np.roll(X,-1,axis=-1)
        U=np.sum(abs(np.roll(X,-1,axis=-1)-X)**2,axis=-1)
        return np.sum(abs(a-1/q)**2,axis=-1)/U
    K=1/(q*np.tan(pi/q)**2)
    gaussian=rng.normal(size=(500,q))+1j*rng.normal(size=(500,q))
    p=rng.dirichlet(np.full(q,.37),size=500)
    assert np.max(test(gaussian/norm(gaussian,axis=1)[:,None]))<=K
    assert np.max(test(np.sqrt(p)))<=K
    theta=2*pi*np.arange(q)/q
    eps=.0003
    modes=np.array([np.sqrt((1+sign*eps*np.cos(theta))/q) for sign in [1,-1]])
    assert max(abs(test(modes)/K-1))<1.e-6
    U=norm(np.diff(modes[:,list(range(q))+[0]],axis=1))**2/2
    co=modes*np.roll(modes,-1,axis=1)
    gain=norm(co[0]-co[1])**2/4
    assert .99*K*U<gain<1.01*K*U
    print('q',q,'critical ratio',round(K,7),'trial curvature ratio',round(gain/U,7))

# Check the normalization in (6) on a non-product state with even ring
# length four and a five-level synthetic cycle. Only the zero onsite
# coefficient and translational symmetry matter for this identity.
q=5
N=4
mu=np.array([0.,-2.,4.,-2.])
D=np.fft.ifft(mu).real
assert abs(D[0])<1.e-12
state=rng.normal(size=(q,)*N)+1j*rng.normal(size=(q,)*N)
state=state/norm(state.ravel())
w=np.zeros(N)
expectation=0j
for color in range(q):
    vec=[]
    for i in range(N):
        rotated=np.moveaxis(state,i,0)
        a=np.zeros_like(rotated)
        a[color]=rotated[(color+1)%q]
        vec.append(np.moveaxis(a,0,i).ravel())
    w+=np.sum(abs(np.fft.fft(np.array(vec),axis=0,norm='ortho'))**2,axis=1)/N
    for i,j in product(range(N),repeat=2):
        expectation+=D[(i-j)%N]*np.vdot(vec[i],vec[j])/N
assert abs(w.sum()-1)<1.e-13 and abs(w@mu-expectation)<1.e-13
print('quantum normalization and ordered-pair energy verified')
