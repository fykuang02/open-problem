import numpy as np
from itertools import product
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
I=np.eye(2)
def kron(xs):
    r=np.ones((1,1))
    for x in xs:r=np.kron(r,x)
    return r
m=[kron([Z]*j+[P]+[I]*(2-j)) for j in range(3) for P in (X,Y)]
edges=[(0,1),(1,2),(0,3),(3,4),(2,5),(4,5)]
P=np.array([1j*m[a]@m[b] for a,b in edges])
def W(g):
    K=np.zeros((6,6),complex)
    for (i,j),v in zip(edges,g):
        K[i,j]=1j*v
        K[j,i]=-1j*v
    return K
def func(K,f):
    d,V=np.linalg.eigh(K)
    return (V*f(d))@V.conj().T
beta=1.3
rng=np.random.default_rng(13545)
base=rng.uniform(-.6,.6,len(P))
d=rng.uniform(-.3,.3,len(P))
O=[]
for z in [-1,1]:
    g=base+z*d
    K=W(g)
    H=np.einsum('i,ijk->jk',g,P)
    f=lambda x:np.log(2*np.cosh(beta*x))
    df=lambda x:beta*np.tanh(beta*x)
    rho=func(H,lambda x:np.exp(-beta*x))
    F=.5*np.trace(func(K,f)).real
    O.append(F)
    assert abs(F-np.log(np.trace(rho)))<1e-11
    for i,p in enumerate(P):
        actual=np.trace(rho@p)/np.trace(rho)
        pred=-np.trace(func(K,df)@W(np.eye(len(P))[i]))/(2*beta)
        assert abs(pred-actual)<1e-11
    vals=np.linalg.eigvalsh(K)
    bound=beta/np.cosh(beta*max(abs(vals)))**2
    for x,y in product(vals,repeat=2):
        w=(df(x)-df(y))/(x-y) if x!=y else beta**2/np.cosh(beta*x)**2
        assert bound-1e-12<=w/beta<=beta+1e-12
nodes,weights=np.polynomial.legendre.leggauss(20)
D=sum(w*.5*np.trace(func(W(base+t*d),df)@W(d)) for w,t in zip(weights,nodes))
assert abs(D-O[1]+O[0])<1e-11
print('two control settings, three quantum spins: 12 conditional scores passed')
print('Hessian bounds and local free-energy difference verified')
