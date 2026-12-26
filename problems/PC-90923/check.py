from fractions import Fraction as F
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import root
from scipy.integrate import quad

# Rank-one positive slack above the optimal eigenvalue
r=[1,2,2]
diag=[F(-1,10),F(1,20),F(1,20)]
G=[[F(1),F(-1,4),F(-1,4)],[F(-1,4),F(1),F(-7,8)],[F(-1,4),F(-7,8),F(1)]]
assert all(sum(G[i][j]*r[j] for j in range(3))==0 for i in range(3))
assert all(diag[i]+F(3,20)==F(r[i]**2,20) for i in range(3))
assert sum(diag)==0
print('alpha=0 limiting shift',*[str(x) for x in diag],'ground energy -3/20')

# Thermal equilibrium of a small discrete bath for a response test only.
V=np.array([[0.,.1,.1],[.1,0.,.2],[.1,.2,0.]])
D=np.diag([-1.,0.,1.])
for beta in (4.,16.,64.,1024.):
    def pops(y):
        e=np.r_[y,-sum(y)]
        E,U=eigh(np.diag(e)+V)
        w=np.exp(-beta*(E-E.min()))
        return (U**2)@(w/w.sum())
    target=.75*np.log(5/3)
    sol=root(lambda y:pops(y)[:2]-1/3,[-.1+target/beta,.05-.5*target/beta])
    if beta==1024:
        assert abs(beta*(sol.x[0]+.1)-target)<.002
        print("scaled shift %.7f asymptotic %.7f"%(beta*(sol.x[0]+.1),target))
    assert np.max(abs(pops(sol.x)-1/3))<1e-10
    print('no-bath beta %g max level error %.8f'%(beta,max(abs(np.r_[sol.x,-sum(sol.x)]-np.array(diag,float)))))
K=16
a=np.diag(np.sqrt(np.arange(1,K)),1)
g=.32
h=np.kron(V+g*g*D@D,np.eye(K))+np.kron(D,g*(a+a.T))+np.kron(np.eye(3),a.T@a)
A=np.kron(D/np.sqrt(2),np.eye(K))
for beta in (1.,4.,16.):
    def value(t):
        E,U=eigh(h+t*A)
        w=np.exp(-beta*(E-E.min()))
        M=U.T@A@U
        return E,M,w/w.sum(),np.dot(w,np.diag(M))/w.sum()
    E,M,p,u=value(0)
    var=np.dot(p,np.diag(M@M))-u*u
    gap=E[None,:]-E[:,None]
    dc=np.sum((p[:,None]-p[None,:])*gap*M**2)
    lower=var*var/(3*var/beta+dc/4)
    slope=(value(-1e-5)[3]-value(1e-5)[3])/2e-5
    assert slope>lower and dc<4*np.linalg.norm(V,2)
    print('truncated bath beta %g lower %.7f observed %.7f'%(beta,lower,slope))
for s in (.01,.1,.5):
    l1=2*quad(lambda t:abs(np.exp(-t)-(1+s)*np.exp(-(1+s)*t)),0,np.inf,points=None)[0]
    assert l1<4*np.log(1+s)
print('frequency discretization L1 test passed')
