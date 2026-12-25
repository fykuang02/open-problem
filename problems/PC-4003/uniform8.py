"""Eight-site always-on comparison for PC-4003. Time in inverse hopping units."""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
from threadpoolctl import threadpool_limits

def electronic():
    # Four up orbitals occupied and four down. All up orbitals precede down.
    bits=[i for i in range(256) if i.bit_count()==4]
    words=[x+(y<<8) for x in bits for y in bits]
    index={w:j for j,w in enumerate(words)}
    d=len(words)
    V=np.zeros(d)
    hops=[]
    sym=[[],[],[]]
    for col,w in enumerate(words):
        u,v=w%256,w//256
        n=[((u>>i)&1)+((v>>i)&1) for i in range(8)]
        V[col]=12*(u&v).bit_count()+4*sum(n[i]*n[i-1] for i in range(8))
        for i in range(8):
            for spin in (0,8):
                a,b=spin+i,spin+(i+1)%8
                if ((w>>b)&1) and not ((w>>a)&1):
                    # A wrapped hop crosses three other electrons of this spin.
                    hops.append((index[w^(1<<a)^(1<<b)],col,(-1)**(i==7)))
        l=lambda x:(x*2)%256+x//128
        rc=lambda x:int(format(255-x,'08b')[::-1],2)
        sym[0].append((index[l(u)+256*l(v)],col,(-1)**(u//128+v//128)))
        sym[1].append((index[v+256*u],col,1))
        sym[2].append((index[rc(u)+256*rc(v)],col,1))
    def mat(entries):
        rows,cols,vals=zip(*entries)
        return sparse.csr_matrix((np.array(vals,float),(rows,cols)),shape=(d,d))
    B=mat(hops)
    H=sparse.diags(V)-B-B.T
    E,G=eigsh(H,k=2,which='SA',tol=2e-14,v0=np.random.default_rng(4003).normal(size=d))
    ground=G[:,0]
    Q=sparse.eye(d,format='csr')
    signs=[]
    for r,entries in enumerate(sym):
        S=mat(entries)
        assert (S@B-B@S).nnz==0 and (S@H-H@S).nnz==0
        sign=np.sign(ground@(S@ground))
        assert np.linalg.norm(S@ground-sign*ground)<1e-9
        signs.append(int(sign))
        # Average over the sign-adjusted signed permutation.
        W=Q
        terms=8 if r==0 else 2
        for _ in range(1,terms):
            W=Q+sign*(S@W)
        Q=W/terms
    # Each nonempty signed orbit supports exactly one normalized column.
    Q=Q.tocsc()
    keep=[j for j in range(d) if Q.indptr[j]<Q.indptr[j+1]
          and min(Q.indices[Q.indptr[j]:Q.indptr[j+1]])==j]
    C=Q[:,keep]
    C=C@sparse.diags(1/np.sqrt(C.multiply(C).sum(axis=0).A1))
    h=(C.T@B@C).tocsr()
    v=(C.T@sparse.diags(V)@C).diagonal()
    psi=C.T@ground
    assert sparse.linalg.norm(C.T@C-sparse.eye(len(psi)))<1e-11
    assert sparse.linalg.norm(B@C-C@h)<1e-11
    assert sparse.linalg.norm(H@C-C@(sparse.diags(v)-h-h.T))<1e-11
    err=np.linalg.norm(H@(C@psi)-E[0]*(C@psi))
    assert np.linalg.norm(ground-C@psi)<1e-10 and err<1e-10
    print("ground %.11f next %.11f errors <1e-10"%(E[0],E[1]),
          "symmetries",signs,"dimension",len(v))
    return h,v,psi

from numba import njit
from math import factorial
t0,spacing,g0=.0191,7.5589,3.e-9
omegaL=t0/2
small=spacing*g0/np.sqrt(omegaL)  # Dimensionless Peierls coupling, before 1/sqrt(h).
harmonics=np.array([3.,5.])
end=40*np.pi

def phase_coeff(nstep,order):
    # Series of exp(i phi) in u=(tau-tau_start)/dt.
    dt=end/nstep
    w=np.array([.5,.55,.45])
    carrier=np.exp(1j*dt*np.arange(nstep)[:,None]*w)
    c=np.array([[1.,-.5,-.5]*(1j*w*dt)**j/factorial(j) for j in range(order)])
    phi=(carrier@c.T).real
    e=np.zeros_like(phi,dtype=complex)
    e[:,0]=np.exp(1j*phi[:,0])
    dphi=phi*np.arange(order)
    for k in range(1,order):
        e[:,k]=1j/k*np.sum(dphi[:,1:k+1]*e[:,k-1::-1],axis=1)
    return e

@njit
def taylor(dt,e,D,P,y,indF,ptrF,valF,indB,ptrB,valB):
    # Two sparse electronic hoppings and a small sparse photon matrix.
    nstep,order=e.shape
    d,m=D.shape
    nz=np.nonzero(P)
    c=np.empty((order+1,d,m),np.complex128)
    left=np.empty_like(y)
    right=np.empty_like(y)
    z=np.empty_like(y)
    for it in range(nstep):
        c[0,:,:]=y
        for k in range(order):
            # left / right are the kth coefficients of exp(+/- i phi) times psi.
            left[:,:]=0.
            right[:,:]=0.
            for j in range(k+1):
                p=e[it,k-j]
                for i in range(d):
                    for l in range(m):
                        q=c[j,i,l]
                        left[i,l]+=p*q
                        right[i,l]+=p.conjugate()*q
            for i in range(d):
                for l in range(m):
                    c[k+1,i,l]=D[i,l]*c[k,i,l]
                    z[i,l]=0.
                for ix in range(ptrF[i],ptrF[i+1]):
                    for l in range(m):
                        x=valF[ix]*left[indF[ix],l]
                        c[k+1,i,l]-=x
                        z[i,l]-=1j*x
                for ix in range(ptrB[i],ptrB[i+1]):
                    for l in range(m):
                        x=valB[ix]*right[indB[ix],l]
                        c[k+1,i,l]-=x
                        z[i,l]+=1j*x
                for t in range(len(nz[0])):
                    r,s=nz[0][t],nz[1][t]
                    c[k+1,i,r]+=P[r,s]*z[i,s]
                for l in range(m):
                    q=(-1j*dt/(k+1))*c[k+1,i,l]
                    c[k+1,i,l]=q
                    y[i,l]+=q
    return y

def propagate(ev,powers,P,steps,order):
    b,v,psi=ev
    def arrays(b):
        b=b.tocsr()
        return b.indices,b.indptr,b.data
    D=v[:,None]+(.5*np.array(powers)@harmonics)[None,:]-56.
    y=np.zeros(D.shape,complex)
    y[:,0]=psi
    e=phase_coeff(steps,order)
    return taylor(end/steps,e,D,P,y,*arrays(b),*arrays(b.T))

def source(ev,steps,order):
    powers=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]
    P=np.zeros((6,6))
    P[1,0]=P[3,1]=P[4,2]=1/np.sqrt(3.)
    P[2,0]=P[4,1]=P[5,2]=1/np.sqrt(5.)
    x=propagate(ev,powers,P,steps,order)
    return source_observables(x)

def source_observables(x):
    gram=x.conj().T@x
    shifts=[]
    for j,k in [(1,3),(2,5)]:
        a=gram[0,j]
        shifts.append(gram[j,j].real-abs(a)**2-abs(2*gram[0,k]-a*a))
    normal=gram[1,2]-gram[1,0]*gram[0,2]
    cov=(gram[4,4]-gram[1,1]*gram[2,2]).real
    return np.array([*shifts,normal.real,normal.imag,cov]),abs(gram[0,0]-1)

def fock(ev,steps,order,K,g):
    # Physical amplitudes on the total-occupation simplex, no division by g in propagation.
    powers=[(a,n-a) for n in range(K+1) for a in range(n+1)]
    m=len(powers)
    ann=np.zeros((2,m,m))
    for j,w in enumerate(powers):
        for r in range(2):
            if w[r]:
                u=list(w)
                u[r]-=1
                ann[r,powers.index(tuple(u)),j]=np.sqrt(w[r])
    field=sum((a+a.T)/np.sqrt(h) for a,h in zip(ann,harmonics))
    x=propagate(ev,powers,g*field,steps,order)
    norm2=np.vdot(x,x).real
    x/=np.sqrt(norm2)
    shifts=[]
    p,q=x@ann[0].T,x@ann[1].T
    for z,a in zip((p,q),ann):
        mean=np.vdot(x,z)
        anomalous=np.vdot(x,z@a.T)-mean**2
        shifts.append((np.vdot(z,z).real-abs(mean)**2-abs(anomalous))/g**2)
    normal=(np.vdot(p,q)-np.vdot(p,x)*np.vdot(x,q))/g**2
    prob=(abs(x)**2).sum(axis=0)
    o=np.array(powers,float)
    cov=((prob@o.prod(axis=1))-(prob@o[:,0])*(prob@o[:,1]))/g**4
    return np.array([*shifts,normal.real,normal.imag,cov]),abs(norm2-1)


def adaptive_source(ev):
    # Independent solver in the interaction picture of both modes, with a
    # different scalar electronic energy shift and direct evaluation of the pulse.
    from scipy.integrate import solve_ivp
    b,v,psi=ev
    b=b.astype(complex)
    c=b.T.tocsr()
    x=np.zeros((len(v),6),complex)
    x[:,0]=psi
    def derivative(tau,y):
        X=y.reshape(x.shape)
        phase=np.exp(2j*np.sin(tau/40)**2*np.cos(tau/2))
        a,d=phase*(b@X),phase.conjugate()*(c@X)
        out=(v[:,None]-30)*X-a-d
        j=-1j*(a[:,:3]-d[:,:3])
        r,s=np.exp(.5j*harmonics*tau)/np.sqrt(harmonics)
        out[:,1]+=r*j[:,0]
        out[:,2]+=s*j[:,0]
        out[:,3]+=r*j[:,1]
        out[:,4]+=r*j[:,2]+s*j[:,1]
        out[:,5]+=s*j[:,2]
        return (-1j*out).ravel()
    res=solve_ivp(derivative,(0,end),x.ravel(),rtol=3e-11,atol=3e-13,
                  method="DOP853",t_eval=[end])
    assert res.success
    x=res.y[:,-1].reshape(x.shape)
    return source_observables(x)


def main():
    ev=electronic()
    print("L=8 periodic. gamma %.11g. mode factors 1/sqrt(3), 1/sqrt(5)"%small)
    print("case       shift3        shift5        real35        imag35        cov35       norm-defect")
    def show(label,res):
        vals,error=res
        print("%-10s"%label,*["% .10g"%x for x in vals],"%.1g"%error,flush=True)
        assert error<2e-9
        return vals
    def delta(name,a,b):
        diff=np.abs(a-b)
        print("%-20s max first four %.3g |cov error| %.3g"%(name,max(diff[:4]),diff[4]))
        return diff
    # Different frames and integrators. The Taylor source additionally isolates
    # finite-gamma changes from integrator changes at fixed step count.
    s=show("adaptive",adaptive_source(ev))
    p=show("series",source(ev,1024,32))
    q=show("refined",source(ev,1536,32))
    k2=show("K2",fock(ev,1024,32,2,small))
    k3=show("K3",fock(ev,1024,32,3,small))
    f=show("K3-fine",fock(ev,1536,32,3,small))
    half=show("K3-x500",fock(ev,1024,32,3,500*small))
    high=show("K3-x1000",fock(ev,1024,32,3,1000*small))
    h4=show("K4-x1000",fock(ev,1024,32,4,1000*small))
    assert np.allclose(q,[.06407659,-.08363348,-.02057260,.04151258,71.178010],
                       atol=2e-7,rtol=2e-8)
    for label,a,b in [("source step",p,q),("source frame",s,q),("Fock step",k3,f),
                      ("K2 to K3",k2,k3),("adaptive to K3-fine",s,f),
                      ("refined to K3-fine",q,f)]:
        err=delta(label,a,b)
        assert max(err[:4])<1e-8 and err[4]<2e-6
    err=delta("K3 to K4 at x1000",high,h4)
    assert max(err[:4])<1e-8 and err[4]<1e-6
    for factor,case in ((500,half),(1000,high)):
        print("K3-%d minus series"%factor,*["% .8g"%x for x in case-p])
    ratio=(high-p)/(half-p)
    print("correction ratios",*["%.6f"%x for x in ratio])
    assert max(abs(ratio-4))<.002

if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()

