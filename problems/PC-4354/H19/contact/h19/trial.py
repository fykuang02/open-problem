import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
# Only the optional parameter search uses SciPy.
import numpy as np

A=np.array([-2.00494,1.53042,.14208,.48637,-.96717,.0045,.24349,.27793,.27544,.0806,.06499,.01472])
def samples(n,sharp=True):
    a=[max((n-1)**2-j**2,0) for j in range(-n,n+1)]
    scale=lambda d:(sum(i*i for i in a)/sum(u*v for u,v in zip(a,a[d:])) if sharp else 1.)
    inds=np.arange(n+1)
    w=2-(inds==0).astype(np.int64)-(inds==n).astype(np.int64)
    tw=(w[:,None]*w[None,:]).ravel()/(4*n*n)
    u,v=(np.pi*t.ravel()/n for t in np.meshgrid(inds,inds))
    return tw,[(np.cos(t)*scale(1),np.sin(t)*scale(1),np.cos(2*t)*scale(2),np.sin(2*t)*scale(2)) for t in (u,v)]
def K(W,v):
    l,b,h,r,s,t,w,f,g=v[:9]
    e=-4*(W[0][0]+W[1][0])
    M=np.zeros((len(e),6,6))
    M[:,0,0]=(1-w/8)*e-l
    M[:,1,1]=(1+s+t/2)*e-l+8+w
    M[:,0,1]=M[:,1,0]=(1+s/2)*e+b
    for i,(c,d,x,y) in enumerate(W):
        j=2+2*i
        co=W[1-i][0]
        for k,a in enumerate((r,s)):
            M[:,k,j]=M[:,j,k]=-2*h+(1-3*k)*w/4+2*a*c-f*x-2*g*c*co
            M[:,k,j+1]=M[:,j+1,k]=2*a*d-f*y-2*g*d*co
        M[:,j,j]=4*h+2*t*c+2*f*x
        M[:,j+1,j+1]=4*h-2*t*c-2*f*x
        M[:,j,j+1]=M[:,j+1,j]=2*t*d+2*f*y
    for i in range(2):
        for j in range(2):M[:,i+2,j+4]=M[:,j+4,i+2]=4*g*W[0][i]*W[1][j]
    return M
def D(p,r,s,t):
    M=np.diag([1-p,p,(p+s)/2,(p-s)/2,(p+s)/2,(p-s)/2])
    M[0,2]=M[2,0]=M[0,4]=M[4,0]=p-r
    M[1,2]=M[2,1]=M[1,4]=M[4,1]=r
    M[2,4]=M[4,2]=t
    return M
def exp(v,tw,W,p=.253,alpha=.0001):
    d=D(p,*v[9:])
    l=np.linalg.cholesky(d)
    Q=np.linalg.inv(l.T)
    H=K(W,v)
    ev,Z=np.linalg.eigh(l.T@H@l)
    norm=np.sqrt(ev**2+alpha**2)
    U=l@Z;T=Q@Z
    M=(U*((1-ev/norm)/2)[:,None,:])@U.transpose(0,2,1)
    Y=(T*((norm-ev)/2)[:,None,:])@T.transpose(0,2,1)
    y=np.einsum('i,ijk->jk',tw,Y)
    def f(z):
        return (z[0]-z[6])*p+z[6]*z[9]-np.sum(D(p,*z[9:])*y)
    val=f(v)
    grad=np.array([np.einsum('i,ijk,ijk',tw,M,K(W,z)-H)+f(z)-val for z in v+np.eye(len(v))])

    worst=val+sum(min((p-b)*t,-b*t) for t,b in zip(grad[9:],v[9:]))
    direct=tw@np.minimum(0,ev).sum(1)+v[0]*p+v[6]*(v[9]-p)
    return grad,val,worst,direct,Y
def optimize(n,p,v=A):
    from scipy.optimize import root
    tok=samples(n)
    for smooth in [.001,.0003,.0001,.00003]:
        def f(z):return exp(z,*tok,p,smooth)[0]
        o=root(f,v,tol=.0000001)
        v=o.x
        grad,val,worst,direct,_=exp(v,*tok,p,smooth)
        print(n,smooth,worst,val,direct,'grad',abs(grad).max(),np.round(v,7),flush=True)
    return v
if __name__=='__main__':
    for n in [16,32,64,96]:
        grad,val,worst,direct,_=exp(A,*samples(n))
        print(n,val,worst,direct,grad)
    optimize(16,.253)
