"""Targeted finite tests for the sharp-wall argument. Run with assertions enabled."""
import os
for var in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[var]="1"
import numpy as np

def wall(n):
    L=n//2
    d=2**n
    states=np.arange(d)
    z=0.5-((states[:,None]>>np.arange(n))&1)
    H=np.diag((z[:,1:]*z[:,:-1]).sum(axis=1))
    for x in range(n-1):
        sel=states[z[:,x]!=z[:,x+1]]
        H[sel^(3<<x),sel]+=0.5
    E,U=np.linalg.eigh(H)
    q=z[:,:L].sum(1)-z[:,L:].sum(1)
    right=z[:,L:].sum(1)
    J=1j*H*(right[None,:]-right[:,None])
    Om=E[:,None]-E[None,:]
    Jb=U.T@J@U
    assert abs(np.linalg.norm(Jb)**2/d-1/8)<1e-12
    ntest=0
    for t in (0.13,0.94,2.07,5.1):
        amp=(U*np.exp(-1j*t*E))@U.T
        prob=abs(amp)**2/d
        assert np.max(abs(prob-prob.T))<1e-13
        # First index final, second index initial.
        drop=q[None,:]-q[:,None]
        d0=drop/2
        V=(prob*d0*d0).sum()
        factor=t*np.sinc(t*Om/(2*np.pi))
        assert abs(V-np.linalg.norm(factor*Jb)**2/d)<1e-12
        # Integrated spectral comparison on [T,2T] vs exponential sampling.
        T=t
        W=2*T*T*np.sum(abs(Jb)**2/(1+(Om*T)**2))/d
        coeff=2*T*T*np.ones_like(Om)*7/6
        mask=abs(Om*T)>1e-5
        v=Om[mask]*T
        coeff[mask]=2*T*T*(1-np.cos(1.5*v)*np.sinc(v/(2*np.pi)))/v**2
        av=np.sum(coeff*abs(Jb)**2)/d
        assert 0.1*W<av<16*W
        # Finite-box version of (18). The RHS is the pairing with a central bond.
        g=((prob.sum(axis=0)*q)@(-z))+(prob@q)@z
        bsum=0.
        for j in range(1-L,L):
            r=z[:,L+j:].sum(1)
            bsum+=np.sum(prob*d0*(r[:,None]-r[None,:]))
        assert abs(np.dot(np.arange(n)+0.5-L,g)-bsum)<1e-12
        for h in (-0.7,-0.125,0.,0.125,0.7):
            eta=2*np.arctanh(h/2)
            ratio=eta/h if h else 1.
            Z=np.cosh(eta/2)**n
            D=np.exp(eta*q[:,None])/Z*np.ones_like(prob)
            a=eta*drop
            mask=(a!=0)
            D[mask]*=np.expm1(a[mask])/a[mask]
            rel=np.prod(1+h*z*np.where(np.arange(n)<L,1,-1),axis=1)
            assert np.max(abs(rel-np.exp(eta*q)/Z))<1e-12
            assert np.sum(prob*D**2)<=np.cosh(eta)**n/Z**2+1e-12
            b0=ratio*(prob*D*d0*d0).sum()
            assert b0+1e-12>=ratio*(1-h*h/4)**L*V
            for j in range(1-L,L):
                r=z[:,L+j:].sum(1)
                dj=r[:,None]-r[None,:]
                b=(prob*dj*(rel/h if h else q)[None,:]).sum()
                assert abs(b-ratio*np.sum(prob*dj*d0*D))<5e-12
                assert (b-b0)**2<=b0*ratio*np.sum(prob*(dj-d0)**2*D)+1e-12
                assert np.sum(prob*(dj-d0)**4)<=3*j*j+1e-12
                ntest+=1
    print(f"open N={n}: {ntest} cut/field/time tests, continuity, first moment and spectral normalization passed")

def support():
    # Translation-class coefficients for a centered operator of range < R.
    rng=np.random.default_rng(14065)
    for R in range(2,33):
        x=rng.normal(size=(9,R))+1j*rng.normal(size=(9,R))
        def G(n):
            return sum(np.linalg.norm(np.convolve(y,np.ones(n)))**2 for y in x)/n
        assert np.isclose(2*G(2*R)-G(R),np.linalg.norm(x.sum(axis=1))**2,rtol=1e-12)
    # Test the projection bound with noncommuting products.
    for n in (3,4,5,6):
        dim=2**n
        y=rng.normal(size=(n,dim,dim))+1j*rng.normal(size=(n,dim,dim))
        y=(y+y.conj().transpose(0,2,1))/2
        z=rng.normal(size=(n,dim))
        M=np.median((z*z).sum(axis=0))
        good=(z*z).sum(axis=0)<=M
        W=(y*z[:,None,:]).sum(axis=0)
        assert np.linalg.norm(W[:,good])**2<=M*np.linalg.norm(y.ravel())**2
    print("31 triangular-weight identities and 4 noncommuting product tests passed")

if __name__=="__main__":
    assert __debug__
    support()
    for n in (4,6,8):
        wall(n)
