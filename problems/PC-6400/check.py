"""Small finite-chain generator checks, and independent scaling checks."""
import numpy as np
from math import sqrt, exp, erfc, log, cosh

def gate(bE,g):
    u=exp(-bE)
    return g*u*(1-u)/(2+g*u*(1+u))

def chain(p,N):
    """Open stationary Ising chain. Assemble updates directly by conditional Gibbs weights."""
    idx=np.arange(2**N)
    S=1.-2.*((idx[:,None]>>np.arange(N))&1)
    w=np.prod(1+p*S[:,:-1]*S[:,1:],axis=1)/2**N
    assert abs(w.sum()-1)<2e-14
    G=np.zeros((len(idx),len(idx)))
    for k in range(N):
        y=idx^(1<<k)
        G[idx,y]=w[y]/(w[y]+w)
    G[idx,idx]=-G.sum(1)
    assert np.max(abs(w@G))<1e-13
    return S,w,G

def propagate(w,G,damping,t):
    """Exact finite-state symmetric eigensolve, optionally with integrated state cost."""
    a=np.sqrt(w)
    H=a[:,None]*G/a[None,:]-np.diag(damping)
    assert np.max(abs(H-H.T))<1e-12
    l,B=np.linalg.eigh(H)
    return ((B*np.exp(l*t))@B.T)*a[None,:]/a[:,None]

def test():
    bE=.93
    g=48
    p=gate(bE,g)
    rho=.77
    N=7
    i=2
    j=4
    t=.64
    S,w,G=chain(rho,N)
    W=w[:,None]*propagate(w,G,np.zeros(len(w)),t)
    def sprod(i):
        return S[:,i,None]*S[None,:,i]
    direct=((W*sprod(i)*sprod(j)).sum()-(W*sprod(i)).sum()*(W*sprod(j)).sum())
    C=S[:,i]@W@S[:,j]
    assert abs(direct-(rho**(2*(j-i))-C*C))<5e-13
    # Check cavity with independent transfer-matrix samples summed exactly.
    R=N//2
    m2=0
    for l in (-1,1):
        for r in (-1,1):
            mask=(S[:,0]==l)&(S[:,-1]==r)
            m2+=(w[mask]@S[mask,R])**2/w[mask].sum()
    assert abs(m2-2*rho**(2*R)/(1+rho**(2*R)))<2e-13
    print('cavity E m^2, structural covariance times nine',m2,direct)
    S,w,G=chain(p,N)
    d,r0=.8,1.55
    def L(y):
        return np.sum(w@propagate(w,G,y,t))
    cov=(L(2*r0+d*(S[:,i]+S[:,j]))-L(r0+d*S[:,i])*L(r0+d*S[:,j]))/16
    lo=d*d*exp(-2*(r0+d)*t-t)*t*t*p**(j-i)/16
    hi=d*d*exp(-2*(r0-d)*t)*t*t*p**(j-i)/16
    assert lo<cov<hi
    print('open-chain gate lower, exact Feynman-Kac covariance, upper',lo,cov,hi)
    x=log(1+sqrt(1+g))
    top=(sqrt(1+g)-1)/(sqrt(1+g)+3)
    assert abs(gate(x,g)-top)<1e-14
    assert max(gate(x+h,g)for h in (-.01,.01))<top
    print('peak bE, eta, tail length',x,top,-1/log(top))
    # Infinite chain rescaled alpha constant in Eq. (7)
    u,v=0.,2.
    for _ in range(80):
        z=(u+v)/2
        if erfc(sqrt(z))>.5: u=z
        else:v=z
    def H(z):
        return .5*(exp(-z)*erfc(sqrt(v)-z/(2*sqrt(v)))+
                   exp(z)*erfc(sqrt(v)+z/(2*sqrt(v))))
    assert abs(H(0)-.5)<1e-14
    def coefficient(n):
        z=np.linspace(0.,15.,n+1)
        f=np.exp(-2*z)-np.array([H(a) for a in z])**2
        f[[0,-1]]*=.5
        return sqrt((z*z@f)/(2*sum(f)))
    coeff=coefficient(20000)
    assert abs(coeff-coefficient(10000))<2e-6
    print('v*, scaled alpha length',v,coeff)
    # Independent walk computation by convolution on a periodic embedding.
    # Boundaries more than 100 rescaled units away for these parameters.
    m=16384
    n=np.minimum(np.arange(m),m-np.arange(m))
    q=2*np.pi*np.fft.fftfreq(m)
    for h in (1/8,1/16,1/32,1/64):
        gamma=1/cosh(h)
        A=np.exp(-n*h)
        def C(t):
            return np.fft.ifft(np.fft.fft(A)*np.exp(t*(gamma*np.cos(q)-1))).real
        a,b=0.,1/(1-gamma)
        for _ in range(48):
            t=(a+b)/2
            if C(t)[0]>.5:a=t
            else:b=t
        F=A**2-C(b)**2
        est=h*sqrt((n*n@F)/(2*sum(F)))
        print('delta, scaled structural half-lag, scaled length',h,b*(1-gamma),est)
    assert abs(est-coeff)<.001
    assert abs(b*(1-gamma)-v)<.001

if __name__=='__main__':
    test()
