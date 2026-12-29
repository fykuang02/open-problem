import numpy as np
from scipy.integrate import solve_bvp
L=1.
D,v,k,J,alpha=0.3,0.6,1.5,0.45,1.
g=lambda x: np.maximum(0.,2*x-1)
def one(lam,mesh):
    def b(x,s,m):
        return v*s-k*(x-0.5)+J*(m-x)+0.8*(g(1-x)-g(x))
    def ode(x,y,par):
        m=par[0]
        p,q,j,T,M=y
        return np.array([(b(x,1,m)*p-j)/D,(b(x,-1,m)*q+j)/D,
                         (alpha+lam*g(x))*q-alpha*p,p+q,x*(p+q)])
    def bc(a,z,par):
        return np.array([a[2],z[2],a[3],a[4],z[3]-1,z[4]-par[0]])
    x=np.linspace(0,1,mesh)
    sol=solve_bvp(ode,bc,x,np.vstack((x*0+0.5,x*0+0.5,x*0,x,x*x/2)),p=[.5],tol=1.e-8)
    assert sol.success
    m=sol.p[0]
    x=np.linspace(0,1,20001)
    p,q,j,T,M=sol.sol(x)
    assert min(p.min(),q.min())>0
    def integ(f):
        return (f.sum()-0.5*(f[0]+f[-1]))/(len(f)-1)
    soft=integ(0.8*g(x)*(p+q))
    wall=soft+D*(p[-1]+q[-1])
    bal=soft+D+integ(x*(p*b(x,1,m)+q*b(x,-1,m)))
    assert abs(wall-bal)<1.e-7
    return m,wall
vals=[]
for lam in (0,0.5):
    a=np.array(one(lam,41))
    assert np.max(abs(a-one(lam,81)))<1.e-7
    vals.append(a[1])
    c=k-v*lam*2/alpha
    B=v+k/2+J+0.8
    coeff=J/2+(1.6+B+k+2*J+3.2+v*lam*2/alpha)*J/(2*c)
    print('alignment %.1f mean %.6f load %.6f error coefficient %.5f'%(lam,*a,coeff))
assert 0<vals[1]-vals[0]<=v*.5/(2*alpha+.5)
