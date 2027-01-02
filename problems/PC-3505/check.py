"""Deterministic spectral and wall-energy checks. Requires NumPy."""
import numpy as np

q0,beta,g,b,Dq,zeta=.2,1.,.1,.2,1.,2.
bc=g*g/(4*beta*q0*q0)
d=3*g**3/(32*beta**2*q0**5)
def Q(u):
    q=q0+0*u
    for _ in range(7):
        q=q-(q*(q*q-q0*q0)-g*u/(2*beta))/(3*q*q-q0*q0)
    return q

def threshold(p,Dp,eta):
    q=Q(p*p)
    A,B,S=2*g*q,g*p*p/(2*q),zeta*q/2
    L=A+B
    C=(Dp-Dq)*B
    U=Dq*L+C
    t=max(0.,(np.sqrt(max(0.,S*C*Dp/eta))-U)/(Dq*Dp))
    return S*(Dp*t+L)/(Dq*Dp*t+U)-eta*t,t,S*L/U

# Direct real-component derivative, in the translating frame.
def jacobian(p,Dp,eta,Gamma,t,alpha):
    q=Q(p*p)
    a=g*q-b*p*p
    def field(y):
        P=p+y[0]+1j*y[1]
        Z=q+y[2]+1j*y[3]
        omega=zeta*t*(np.cos(2*alpha)*y[3]-np.sin(2*alpha)*y[2])/(4*(Gamma+eta*t))
        fp=-(a+b*abs(P)**2)*P+g*Z*P.conjugate()+1j*omega*P-Dp*t*(P-p)
        fq=-beta*(abs(Z)**2-q0*q0)*Z+g/2*P**2+2j*omega*Z-Dq*t*(Z-q)
        return np.array([fp.real,fp.imag,fq.real,fq.imag])
    return np.column_stack([(field(dy)-field(-dy))/2e-6 for dy in 1e-6*np.eye(4)])

def growth(*args):
    return np.linalg.eigvals(jacobian(*args)).real.max()

p=.1
for Dp,eta in ((4,.02),(4,5.),(.55,.02)):
    crit,t,lw=threshold(p,Dp,eta)
    print("Dp, eta, threshold, k^2, long-wave threshold",Dp,eta,crit,t,lw)
    if t>0:
        assert abs(growth(p,Dp,eta,crit,t,0))<1e-9
        mid=(crit+lw)/2
        assert growth(p,Dp,eta,mid,1e-5,0)<0<growth(p,Dp,eta,mid,t,0)
    else:
        assert growth(p,Dp,eta,crit*.99,1e-5,0)>0
    assert max(growth(p,Dp,eta,crit*1.01,s,h) for s in np.geomspace(1e-5,5,40)
               for h in np.linspace(0,np.pi/2,9))<0

for Dp in (.55,4.):
    p=.003
    crit,t,lw=threshold(p,Dp,.4)
    ratio=(crit/(zeta*q0/(2*Dq))-1)*4*q0**2/p**2
    pred=g/(beta*q0)-(Dp-Dq)/Dq
    assert t==0 and abs(pred-ratio)<.001
    print("screening shift coefficient, prediction",ratio,pred)

# Evaluate the projected lower action and the relaxing real path upper action.
s,ws=np.polynomial.legendre.leggauss(72)
v,wv=np.polynomial.legendre.leggauss(12)
v,wv=(v+1)/2,wv/2
for bnow in (b,bc):
    for p in (.10,.05,.025,.0125):
        Dp=4.
        r=p*s
        u=r*r
        # Integral remainder of f(u)-f(p^2) after the stationary linear term.
        q=Q(p*p+(u[:,None]-p*p)*v)
        fpp=(bnow-g*g/(2*beta*(3*q*q-q0*q0)))/2
        diff=(u-p*p)**2*np.sum(wv*(1-v)*fpp,axis=1)
        qr=g*r/(beta*(3*Q(u)**2-q0*q0))
        lo=p*np.sum(ws*np.sqrt(2*Dp*diff))
        hi=p*np.sum(ws*np.sqrt(2*(Dp+Dq*qr**2)*diff))
        if bnow>bc:
            ref=2*np.sqrt(2*Dp*(bnow-bc))*p**3/3
        else:
            ref=p**4*np.sqrt(Dp*d/3)*np.sum(ws*(1-s*s)*np.sqrt(2+s*s))
        print("b, p, tension bounds divided by asymptote",bnow,p,lo/ref,hi/ref)
        assert 0<lo<=hi
    assert max(abs(lo/ref-1),abs(hi/ref-1))<.003
