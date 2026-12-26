"""Direct ring symbols vs. periodized image formulas, without small-k fitting."""
import numpy as np
from scipy.special import zeta
from scipy.linalg import circulant

def run(N,W,alpha):
    p=1+alpha
    r=np.minimum(np.arange(N),N-np.arange(N))
    norm=2*W**p*zeta(p,W)-1
    short=(1+r/W)**(-p)/norm
    U=(W/N)**p*(zeta(p,1+(W+r)/N)+zeta(p,1+(W-r)/N))/norm
    A=short+U
    e=U.sum()
    S=short/short.sum()
    assert abs(A.sum()-1)<5e-13
    b=(W/N)**alpha
    diff=lambda f:np.roll(f,-1)-f
    seam=np.sum(abs(diff(diff(U))))*N*N/b
    sh=np.fft.fft(S).real
    ah=np.fft.fft(A).real
    assert np.max(abs(sh-(ah-np.fft.fft(U).real)/(1-e)))<1e-13
    sh[0]=ah[0]=1
    peak=np.zeros(4)
    for eta in [1.,.51,.03,8*b,1.2*b,b,.8*b,.1*b,1/N]:
        if eta>1:continue
        t=1-eta
        ell=min(N,W*eta**(-1/alpha))
        B=(1+r/ell)**(-p)/(eta*ell)
        D=(W+r)**(alpha-2)*(ell+r)**(1-alpha)
        F=sh/(1-t*sh)
        f=np.fft.ifft(F).real
        peak[0]=max(peak[0],max(abs(f)/B))
        if ell<N*(1-1e-12):
            peak[1]=max(peak[1],max(abs(diff(f))/(D*B)))
        else:
            rem=F.copy()
            rem[0]=0
            peak[2]=max(peak[2],max(abs(np.fft.ifft(rem)))*N*b)
        for xi in (-1.,np.exp(.8j)):
            z=xi*t
            g=np.fft.ifft(sh/(1-z*sh))
            peak[3]=max(peak[3],max(abs(g)*W*(1+r/W)**p))
            if N<100:
                M=circulant(S)
                direct=np.linalg.solve(np.eye(N)-z*M,M[:,0])
                assert np.max(abs(direct-g))<1e-12
        if eta>=2*e:
            x=ah/(1-e)
            delta=F-x/(1-t*x)
            rhs=-np.fft.fft(U)/((1-e)*(1-t*x)*(1-t*sh))
            assert np.max(abs(delta-rhs))<1e-9*max(1,np.max(abs(rhs)))
    assert np.all(np.isfinite(peak)) and min(peak)>0 and seam<200
    print(N,W,alpha,*(f"{v:.5f}" for v in [e/b,seam,*peak]))

print("N W alpha missing/mass-scale seam-TV value gradient nonzero complex")
for a in (1.13,1.5,1.89):
    for n,w in ((63,4),(64,4),(2047,13),(8192,31),(65537,96)):
        run(n,w,a)
