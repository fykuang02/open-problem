"""Interacting chain with a quantum end spin. Floating-point checks of scalar pressure derivatives."""
import numpy as np
from scipy.optimize import root
from scipy.special import logsumexp
I=np.eye(2)
Z=np.diag([1.,-1.])
X=np.array([[0.,1.],[1.,0.]])
J,h=.8,.22
K=.45*np.kron(Z,I)+.77*np.kron(X,Z)+.31*np.kron(Z,X)
P=[.71*X+.33*s*Z for s in (-1,1)]
target=np.diag([.7,.3])
beta=1.3

def weights(n,b):
    s=np.array([-1.,1.])
    T=np.exp(b*(J*np.outer(s,s)+h*s[None,:]))
    if n is None:
        vals,v=np.linalg.eig(T)
        w=np.abs(v[:,np.argmax(vals)])
    else:
        w=np.linalg.matrix_power(T,n-1)@np.ones(2)
    w*=np.exp(b*h*s)
    return w/w.sum()

def trial(n,b,t):
    w=weights(n,b)
    vals=[]
    for u,H in zip(w,P):
        vals.extend(np.log(u)-b*np.linalg.eigvalsh(H))
    norm=logsumexp(vals)
    def evaluate(y):
        A=y[0]*X+y[1]*Z
        a=np.zeros((2,2))
        for u,H in zip(w,P):
            d,V=np.linalg.eigh(np.kron(A,I)-b*np.kron(I,H)-t*K)
            B=(V*np.exp(d))@V.T
            a+=u*np.trace(B.reshape(2,2,2,2),axis1=1,axis2=3)
        a0=np.trace(a)
        return np.trace(A@target)-np.log(a0)+norm, a/a0
    def residual(y):
        a=evaluate(y)[1]-target
        return [np.trace(a@X),np.trace(a@Z)]
    sol=root(residual,[0.,.7])
    assert np.linalg.norm(residual(sol.x))<1e-9
    return evaluate(sol.x)[0]

def data(n,step=1.e-5):
    b=beta
    value=trial(n,b,b)
    local=(trial(n,b,b+step)-trial(n,b,b-step))/(2*step)
    excess=(trial(n,b+step,b+step)-trial(n,b-step,b-step))/(2*step)
    return np.array([value,local,excess])

ref=data(None)
print("length   reduced free cost   local energy   excess energy")
for n in (1,3,8,16,40,None):
    v=data(n)
    print("%s   %.9f   %.9f   %.9f"%(n or "limit",*v))
    if n==40:
        assert np.max(abs(v-ref))<1e-7
assert np.max(abs(ref-data(None,3.e-5)))<1e-7
assert abs(ref[1]-ref[2])>1e-4
