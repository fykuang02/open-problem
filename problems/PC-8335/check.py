"""Projected jumps. Units hbar=m=omega=1, total Gaussian kernel weight one."""
import math
import numpy as np
import scipy.linalg as la
from scipy.special import roots_hermitenorm, eval_genlaguerre, gammaln, roots_legendre
from threadpoolctl import threadpool_limits

def generator(N,b,s):
    k,w=roots_hermitenorm(2*N+3)
    k=k*s/math.sqrt(1+s*s)
    w=w/math.sqrt(2*math.pi*(1+s*s))
    row,col=np.indices((N,N+1))
    low,high=np.minimum(row,col),np.maximum(row,col)
    coeff=np.exp((gammaln(low+1)-gammaln(high+1))/2)
    x=np.diag(np.sqrt(np.arange(1,N+1)*0.5),1)
    x=x+x.T
    i,j=np.nonzero((row[:,:N]+col[:,:N])%2==0)
    J=[]
    for t,a in zip(k,w):
        u=t/math.sqrt(2)
        D=coeff*np.where(row>=col,u,-u)**(high-low)*eval_genlaguerre(low,high-low,u*u)
        J.append(math.sqrt(a)*((1-b*t*t/2)*D[:,:N]-b*t*(D@x[:,:N])))
    J=np.array(J)
    B=np.einsum('kij,kil->jl',J,J)
    A=J.reshape(len(k),-1)
    M=(A.T@A).reshape(N,N,N,N).transpose(0,2,1,3)
    a,c=i[:,None],j[:,None]
    L=M[a,c,i,j]-.5*(B[a,i]*(c==j)+B[c,j]*(a==i))-1j*np.diag(i-j)
    return L,i,j,x

def readout(N,i,j,nr,nt):
    r,w=roots_legendre(nr)
    r=(r+1)*N*2
    w=w*N*2/nt
    n=np.arange(N)
    V=np.exp(.5*(np.log(r[:,None])*n-r[:,None]-gammaln(n+1)))
    R=V[:,i]*V[:,j]
    # parity permits angles modulo pi
    F=np.exp(1j*np.pi*np.outer(np.arange(nt)/nt,j-i))
    def q(a):
        y=(R@(a*F).T).real
        assert y.min()>=-1e-12
        return np.maximum(y,1e-290)
    def obs(state,vel,stat):
        u=q(state)
        h=np.log(u/q(stat))
        du=(R@(vel*F).T).real
        return np.array([np.sum(w[:,None]*u*h),-np.sum(w[:,None]*du*h),np.sum(w[:,None]*u)])
    return obs

def test(N,b=1.,s=.32):
    L,i,j,x=generator(N,b,s)
    tr=(i==j)*1.
    H=L.copy()
    H[0,:]=tr
    goal=np.eye(1,len(i)).ravel()
    stat=la.solve(H,goal)
    mat=np.zeros((N,N),complex)
    mat[i,j]=stat
    assert la.norm(L@stat)<1e-10 and la.norm(mat-mat.T.conj())<1e-10
    assert la.eigvalsh(mat)[0]>-1e-11
    mu=s*s
    exact=(1-3*b*mu+15*b*b*mu**2/4+b*b)/(4*b-9*b*b*mu)
    mom=np.trace(mat@(x@x)[:N,:N]).real
    print('N',N,'b',b,'sigma',s,'stationary p2',round(mom,8),'bulk',round(exact,8))
    obs=readout(N,i,j,3*N,2*N)
    obs2=readout(N,i,j,4*N,3*N)
    ini=tr*(1/11.)**i
    ini=ini/(ini@tr)
    ts=np.arange(0,16.01,.25)
    from scipy.sparse.linalg import expm_multiply
    traj=expm_multiply(L,ini,start=0,stop=ts[-1],num=len(ts))
    out=np.array([obs(a,L@a,stat) for a in traj])
    refined=np.array([obs2(a,L@a,stat) for a in traj])
    assert np.max(abs(out-refined))<1e-8 and np.max(abs(out[:,2]-1))<1e-9
    assert abs(exact-mom)<2e-5
    dn=.5*mu*(1-3*b*mu+15*b*b*mu**2/4+b*b-(4*b-9*b*b*mu)*.6)
    assert abs(dn-(i*tr)@(L@ini))<1e-10
    assert np.min(out[:,1])>2e-6
    print("initial dn/dt %.8e, thermal proxy rate %.8e"%(dn,dn*(1/1.1-(1-math.exp(-4*b)))))
    print('t D rate')
    for k in [0,1,2,4,8,16,32,64]:
        print('%5.2f %.9e %.9e'%(ts[k],*out[k,:2]))
    print('minimum rate %.8e at %.2f'%(out[:,1].min(),ts[out[:,1].argmin()]))
    return out[:,:2]

if __name__=='__main__':
    with threadpool_limits(limits=1):
        for b,s in [(1.,.32),(1.5,.22),(2.,.21)]:
            vals=[test(N,b,s) for N in (24,32,44)]
            diff=np.max(np.abs(vals[1]-vals[2]),axis=0)
            print("32 to 44 max changes bounded by 1e-7 (D), 2e-8 (rate)")
            assert diff[0]<1e-7 and diff[1]<2e-8
