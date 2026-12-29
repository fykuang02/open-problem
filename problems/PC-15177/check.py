"""Six-site proper marginal and analytic fixed-ratio checks, Python with NumPy."""
import numpy as np
from math import tanh, log, cosh
N=6
I=np.eye(2)
X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([1.,-1.])
def term(*ops):
    d=dict(ops)
    a=np.array([[1.]])
    for j in range(N):
        a=np.kron(a,d.get(j,I))
    return a
def entropy(rho,reg):
    comp=[i for i in range(N) if i not in reg]
    order=list(reg)+comp
    r=rho.reshape([2]*(2*N)).transpose(order+[j+N for j in order])
    n=2**len(reg)
    m=2**len(comp)
    p=np.linalg.eigvalsh(np.einsum('aibi->ab',r.reshape(n,m,n,m)))
    assert min(p)>0 and abs(sum(p)-1)<1.e-11
    return -sum(p*np.log(p))
def cmi(H):
    # A=0, B=(1,4), C=5, exterior=(2,3).
    u,V=np.linalg.eigh(H)
    p=np.exp(-u)
    rho=(V*p)@V.T/sum(p)
    return sum(c*entropy(rho,z) for c,z in
      [(1,[0,1,4]),(1,[1,4,5]),(-1,[1,4]),(-1,[0,1,4,5])])
alpha=.8
short=.14*sum(term((i,Z),(j,Z)) for i,j in [(0,1),(1,2),(3,4),(4,5)])
short+=.23*sum(term((i,X)) for i in range(N))
long=term((0,Z),(5,Z))
assert abs(cmi(short))<1.e-12
print("R | pair / g^2 | noncommuting proper CMI / g^2")
for R in [5,10,20,40,80,160]:
    # These are reduced tensor products after omitting independent spacer spins.
    g=.2*R**(-alpha)
    exact=g*tanh(g)-log(cosh(g))
    x=cmi(g*long)
    y=cmi(short+g*long)
    assert abs(x-exact)<1.e-12 and 0<y<g*g
    print(R,"%.6f %.6f"%(x/g**2,y/g**2))
assert abs(x/g**2-.5)<1.e-4
for a in [.05, .8, 1., 5., 40.]:
    eps=1-2**(-1/(2*a))
    assert abs((1-eps)**(-2*a)*4/9-8/9)<1e-12
