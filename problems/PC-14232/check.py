"""Common collision kernel and illustrative tilted-orbit calculation."""
import numpy as np
pi=np.pi

def rates(phi,alpha,gamma1=1.,gamma2=1.,g=1.25,base=.04):
    C=1+alpha*np.cos(4*phi)
    A=g*(1+3*np.sin(2*phi)**2)
    shared=(min(gamma1,gamma2)-base)/2
    first=(gamma1-min(gamma1,gamma2))/2
    second=(gamma2-min(gamma1,gamma2))/2
    r=shared+first+second+base
    back=(C-r)/2
    stay=A-r-back
    rho=1-back/stay
    assert min(shared,first,second,base)>=0 and back.min()>0
    assert stay.min()>0 and abs(rho).max()<1
    return C,A,base,shared,first,second,back,stay,rho

def kernel(alpha,g1,g2,N=128):
    i=np.arange(N);phi=i*2*pi/N;j=np.eye(N)
    C,A,base,s,u,v,b,q,rho=rates(phi,alpha,g1,g2)
    W=(base/N*np.ones((N,N))
       +s*(j[(i+N//4)%N]+j[(i-N//4)%N])/2
       +u*(j[(N//4-i)%N]+j[(3*N//4-i)%N])/2
       +v*(j[-i%N]+j[(N//2-i)%N])/2
       +b[:,None]*j[(i+N//2)%N]+np.diag(q))
    K=np.diag(A)-W
    assert np.max(abs(W-W.T))<1e-13 and W.min()>=0
    assert np.max(abs(W.sum(1)-A))<1e-13
    assert max(abs(A-q*rho-C))<1e-13
    assert np.max(abs(K@(j-j[(i+N//2)%N])-C[:,None]*(j-j[(i+N//2)%N])))<1e-13
    for f,h in ((np.cos(2*phi),g1),(np.sin(2*phi),g2)):
        assert np.max(abs(K@f-h*f))<1e-13
    assert np.linalg.eigvalsh(K)[1]>=base-1e-12
    return A-q*rho**2

def admr(N,alpha=.31):
    phi=np.arange(N)*2*pi/N
    k=np.fft.fftfreq(N)*N
    D=np.fft.ifft((1j*k[:,None])*np.fft.fft(np.eye(N),axis=0),axis=0)
    t=np.sin(2*phi)+.73*np.sin(6*phi)-.27*np.sin(10*phi)
    C,A,base,s,u,v,b,q,rho=rates(phi,alpha)
    assert np.max(abs(A-q*rho-C))<1e-13
    def response(psi,kappa):
        H=.20*D+np.diag(C+1j*.20*kappa*np.sin(phi-psi))
        return np.vdot(t,np.linalg.solve(H,t)).real/N
    return np.array([response(0,0)/response(psi,5) for psi in [0,pi/8,pi/4]])

for alpha in [.31,.32,.29,.36,.42,.45]:
    second=kernel(alpha,1,1)
    kernel(alpha,1,.65)
    kernel(alpha,.6,1)
    print('alpha, minimum antinodal out-rate, example second harmonic (A,N)',
          round(alpha,2),round((3*(1+alpha)+.5)/4,6),
          round(second[0],6),round(second[len(second)//8],6))
a,b=admr(127),admr(255)
assert np.max(abs(a-b))<1e-9
print('illustrative rho(kappa=5)/rho(kappa=0), same perpendicular field',b)
