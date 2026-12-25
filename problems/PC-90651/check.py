"""Small finite-cluster checks, no truncation inside a number sector."""
import numpy as np
from scipy.linalg import eigh

def comps(n,m):
    if m==1:
        yield (n,)
        return
    for j in range(n+1):
        for a in comps(n-j,m-1):
            yield (j,)+a

t,U,mu=.09,3.,.04
eta=np.array([-.36,.42,.39,-.23])
d=4
links=[(0,1),(1,3),(3,2),(2,0)]
B=np.zeros((d,d))
for i,j in links:
    B[i,j]=B[j,i]=1
M=int(np.ceil(2*d*(.5*U+mu+max(abs(eta))+4*t)/U))+1
prev=None
levels=[]
for N in range(M+1):
    st=list(comps(N,d))
    z=np.array(st)
    H=np.diag(z@(eta-mu)+.5*U*np.sum(z*(z-1),axis=1))
    if N:
        index={a:k for k,a in enumerate(prev)}
        b=np.zeros((d,len(prev),len(st)))
        for k,a in enumerate(st):
            for x,j in enumerate(a):
                if j:
                    y=list(a)
                    y[x]-=1
                    b[x,index[tuple(y)],k]=j**.5
        for i,j in links:
            H-=t*(b[i].T@b[j]+b[j].T@b[i])
    E,V=eigh(H,subset_by_index=[0,0])
    levels.append((E[0],V[:,0],z))
    prev=st
N=np.argmin([x[0] for x in levels])
assert 0<N<M
E,v,z=levels[N]
dm,dp=levels[N-1][0]-E,levels[N+1][0]-E
a=np.sqrt((v*v)@z)
lhs=(eta-mu+dm)*a
rhs=t*B@a
assert np.all(lhs<=rhs+1e-9)
addition=np.linalg.eigvalsh(np.diag(eta-mu+2*U*a*a)-t*B)[0]
assert dp<=addition+1e-9
print("N",N,"removal %.7f addition %.7f creation bound %.7f"%(dm,dp,addition))
# Independent single-particle test of tuning through zero and (6).
from scipy.optimize import brentq
from scipy.sparse import diags, kronsum
from scipy.sparse.linalg import eigsh, spsolve
for R in [4,7,11]:
    width = 2*R+1
    link = diags([-t*np.ones(width-1)]*2,[-1,1])
    lap = kronsum(link,link,format="csr")
    i,j = np.mgrid[-R:R+1,-R:R+1]
    core = (np.maximum(abs(i),abs(j))<=1).ravel()
    def H(v):
        return lap+diags(np.where(core,v,.76)-mu)
    def lam(v):
        return eigsh(H(v),1,which="SA",v0=np.ones(width**2),return_eigenvectors=False)[0]
    delta = .012
    roots = [brentq(lambda v:lam(v)-w,-.55,.67) for w in (-delta,delta,2*delta)]
    assert roots[1]-roots[0]>=2*delta-1.e-9
    assert roots[2]-roots[1]>=delta-1.e-9
    load = (1.*(abs(i)==R)+1.*(abs(j)==R)).ravel()
    load *= t*(4*t/(.76-mu))**(R//2)
    trial = spsolve(H(roots[1]),load)
    assert trial.min()>=0
    ratio = delta*np.linalg.norm(trial)/np.linalg.norm(load)
    assert ratio<=1+1.e-8
    print("inner radius %d interval %.6f coercivity ratio %.6f" %
          (R,roots[2]-roots[1],ratio))
