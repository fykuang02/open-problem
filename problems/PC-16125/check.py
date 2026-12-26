"""Direct finite-rank Fredholm determinants vs the two hydrodynamic coefficients."""
import numpy as np
from scipy.special import jv
from scipy.integrate import quad_vec

X,Y,tau=-.25,.375,.55
K,phase=3.1,.16

def F(x):
    s=1-(x/2)**2
    return np.where(s>0,.68*np.exp(1-1/np.maximum(s,1e-12)),0.)

def hydro(X):
    v=2*np.sin(2*np.pi*np.arange(512)/512)
    def vals(x):
        n=F(x-tau*v)
        return np.array([n.mean(), (n*n).mean(), (n**3).mean()])
    rho,m2,m3=vals(X)
    a,b,c=quad_vec(vals,-2-2*tau,X,epsabs=2e-13,epsrel=2e-13)[0]
    alpha=1-m2/(2*rho)
    delta=1-m2/rho
    gamma=m3/rho-m2/(2*rho)-(m2/rho)**2/2
    f=lambda j:.55*K**j*np.cos(K*a+phase+j*np.pi/2)
    h=lambda j:.25*K**j*np.sin(K*a+phase+j*np.pi/2)
    return rho,a-b,a-3*b+2*c,alpha,delta,gamma,f,h

def asymptotics():
    p,v,w,a,d,g,f,h=hydro(X)
    q,V,_,b,_,_,F,H=hydro(Y)
    z=b+d
    c1=v*f(1)*F(1)+d*f(0)*F(1)
    c2=(g*f(1)*F(1)
        +(v*a+w/2)*f(2)*F(1)+(v*z+w/2)*f(1)*F(2)
        +v*v/2*(f(2)*F(2)+f(3)*F(1))+v*V/2*f(1)*F(3)
        +d*F(1)*(a*f(1)+v/2*f(2))
        +f(0)*((b*d+d*d/2+g)*F(2)+V*d/2*F(3)))
    e1=h(0)*H(0)
    e2=(a*h(1)*H(0)+z*h(0)*H(1)+v/2*h(2)*H(0)
        +V/2*h(0)*H(2)+v*h(1)*H(1))
    return p*q*np.array([c1,c2,e1,e2])

def microscopic(L):
    # Initially occupied orbitals have indices in (-2L,2L).
    # Bessel phases i^(m-n) are diagonal gauge factors.
    r=np.arange(-2*L+1,2*L)
    i,j=int(X*L),int(Y*L)
    l=-int((2+2*tau)*L)-75
    m=np.arange(l,j+1)
    bessel=jv(np.arange(l-r[-1],j-r[0]+1),2*tau*L)
    A=bessel[m[:,None]-r[None,:]-(l-r[-1])]*np.sqrt(F(r/L))
    def cond(sites,u,v):
        B=A[np.array(sites)-l]
        R=B@B.T
        weight=np.linalg.det(R)
        # Remove conditioned sites by projecting off their row vectors.
        D=A-(A@B.T)@np.linalg.solve(R,B)
        a=K*(u*(m<=i)+v)/L
        phasefactor=sum(a[k-l] for k in sites)
        M=np.eye(len(r))+D.T@(np.expm1(1j*a)[:,None]*D)
        return weight*np.exp(1j*phasefactor)*np.linalg.det(M)
    x=.55*(np.exp(1j*phase)*cond([i],1,0)).real
    y=.55*(np.exp(1j*phase)*cond([j],0,1)).real
    P=(np.exp(2j*phase)*cond([i,j],1,1)).real
    M=cond([i,j],1,-1).real
    return np.array([.55**2*(M+P)/2-x*y,.25**2*(M-P)/(2*L)])

if __name__=='__main__':
    c1,c2,e1,e2=asymptotics()
    print('intrinsic C1,C2  %.9f %.9f'%(c1,c2))
    print('added mode E1,E2 %.9f %.9f'%(e1,e2))
    print('L  L^2(C-C1/L)  L^2(E-E1/L)  L^3 joint absolute error')
    values={}
    for L in [16,32,64,128,192]:
        k=(L*microscopic(L)-[c1,e1])*L
        err=abs(k-[c2,e2])
        print('%d  %.8f   %.8f   %.6f'%(L,*k,L*sum(err)))
        values[L]=k
    extrapolated=3*values[192]-2*values[128]
    print('128/192 extrapolation %.8f  %.8f'%tuple(extrapolated))
    assert max(abs(extrapolated-[c2,e2]))<.001
    assert max(err)<.02
