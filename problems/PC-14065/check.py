"""Off-centre response in finite XXX chains and a separate long-wave test."""
import numpy as np
from scipy.integrate import quad

def check(N,t,h):
    states=np.arange(2**N)
    z=((states[:,None]>>np.arange(N))&1)-.5
    H=np.diag((z[:,1:]*z[:,:-1]).sum(axis=1))
    for j in range(N-1):
        f=states[z[:,j]!=z[:,j+1]]
        H[f,f^(3<<j)]=.5
    l,V=np.linalg.eigh(H)
    P=abs((V*np.exp(-1j*t*l))@V.T)**2/len(states)
    Q=z[:,:N//2].sum(1)-z[:,N//2:].sum(1)
    cut=z[:,N//2:].sum(1)
    d=cut[:,None]-cut[None,:]
    u=2*np.arctanh(h/2)
    Z=np.cosh(u/2)**N
    weights=np.prod(1+h*z*np.sign(N-.5-2*np.arange(N)),axis=1)
    final=weights@P.T@z
    initial=weights@z/len(states)
    response=(final-initial)/u
    lin=(Q@P.T@z-Q@z/len(states))
    var=(P*d*d).sum()
    err=(np.sinh(u*(Q[None,:]-Q[:,None])/2)/
         np.where(d==0,1,u*d)*np.cosh(u*(Q[:,None]+Q[None,:])/2)/Z-1)
    bound=np.sqrt((P*d**2*err**2).sum())
    for j in range(N):
        dz=z[:,j,None]-z[None,:,j]
        assert abs(lin[j]-(P*d*dz).sum())<1e-10
        assert abs(response[j]-(P*d*dz*(1+err)).sum())<1e-10
        R=z[:,j:].sum(1)
        diff=R[:,None]-R[None,:]
        assert abs(sum(response[j:]-lin[j:]))<=bound*np.sqrt((P*diff**2).sum())+1e-11
    assert np.linalg.norm(response-lin)<=bound+1e-10
    assert abs(sum(lin[N//2:])-var)<1e-10
    return np.linalg.norm(response-lin),bound

for N in (4,6,8):
    for h in (.2,.1,.05):
        a,b=check(N,1.73,h)
        print('N %d h %.2f   l2 error %.8f   Cauchy bound %.8f'%(N,h,a,b))

# A symmetric discrete displacement law with first moment carrying a vanishing ballistic tail.
for s in (10,40,160):
    def C(p):
        return (1-1/s)*np.cos(p)+np.cos(s*p)/s
    val=quad(lambda p:(1-C(p))/p**2,0,10,points=np.linspace(0,10,5*s),limit=10*s)[0]
    tail=quad(lambda p:1/p**2,10,np.inf)[0]
    for a,w in [(1,1-1/s),(s,1/s)]:
        tail-=w*quad(lambda p:1/p**2,10,np.inf,weight='cos',wvar=a)[0]
    height=(val+tail)/(2*np.pi)
    print('s %d   height %.8f   core-only %.8f'%(s,height,.25))
    assert abs(height-(2-1/s)/4)<1e-7
