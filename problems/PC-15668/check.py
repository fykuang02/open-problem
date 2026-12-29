import itertools,math
import numpy as np
from scipy.integrate import quad
from threadpoolctl import threadpool_limits
r=math.sqrt(1+math.sqrt(2)/20)
z=[(0,1),(2,3),(4,5)]
states=list(itertools.product([-1,1],repeat=6))
B=np.array(states)
deltas=-r*np.stack([B[:,i]+B[:,j] for i,j in z],axis=1)
def coherent(u):
    v=np.empty(80);v[0]=math.exp(-u*u/2)
    for i in range(1,len(v)): v[i]=v[i-1]*u/math.sqrt(i)
    return v
K=np.zeros((64,64))
for i,j,is_y in [(0,2,False),(0,4,True)]:
    for k,s in enumerate(B):
        u=s.copy();u[i]*=-1;u[j]*=-1
        h=states.index(tuple(u))
        overlap=np.prod([coherent(a)@coherent(b) for a,b in zip(deltas[k],deltas[h])])
        assert abs(overlap-math.exp(-4*r*r))<1e-13
        K[h,k]=(-s[i]*s[j] if is_y else 1)
print('transverse overlap %.9f'%math.exp(-4*r*r))
energies=-4*r*r*np.arange(4)
gap=min(abs(x-y-m) for x in energies for y in energies for m in range(1,30))
assert gap>.1
print('slow complement separation %.7f'%gap)
t=2*math.pi
u=-1j*quad(lambda x:r*x/t*math.cos(x),0,t)[0]+quad(lambda x:r*x/t*math.sin(x),0,t)[0]
assert abs(u+r)<1e-12
print('ramp displacement %.7f'%u.real)
# Independent residual test with a small noncommuting three-spin fast sector.
X=np.array([[0,1],[1,0.]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
I=np.eye(2)
kron=lambda a,b,c: np.kron(np.kron(a,b),c)
A=kron(Z,I,I)+.2*kron(I,Z,Z)
S=[kron(X,I,I)+kron(I,X,I),kron(Y,I,I)+kron(I,I,Y)]
def test(eps):
    om=eps**-3
    a=np.diag(np.sqrt(np.arange(1,4)),1)
    L=[np.kron(a,np.eye(4)),np.kron(np.eye(4),a)]
    N=sum(x.T@x for x in L)
    V=sum(np.kron(s,x+x.T) for s,x in zip(S,L))
    P=np.kron(np.eye(8),np.eye(16)[:,:1])
    R=np.kron(np.eye(8),np.diag([0 if j==0 else 1/j for j in N.diagonal()]))
    H=np.kron(A,np.eye(16))+om*np.kron(np.eye(8),N)+math.sqrt(eps*om)*V
    F=P-eps**2*R@V@P+eps**4*R@V@R@V@P
    target=A-eps*sum(s@s for s in S)
    return np.linalg.norm(H@F-F@target,ord=2)
with threadpool_limits(limits=1):
    for eps in (.1,.05,.025,.0125):
        err=test(eps)
        assert err<30*eps**2
        print("epsilon %.4f residual/epsilon^2 %.6f"%(eps,err/eps**2))
