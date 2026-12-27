"""Consistency checks, no simulation of the width-eight ground state."""
from math import cosh, sin, cos, pi, sqrt, log, erf, exp

def metric(d):
    return 3*(6+2*cosh(2))+abs(d)*(4+4*cosh(2))

for t2 in [0, -0.6]:
    M=metric(t2)
    print("t2/J1 = %4.1f  M = %.8f  T/R = %.10f"%(t2,M,1/(2*M)))

for K in [0.35,1.64,1.84]:
    def integral(x):
        return x**(2-K)/((1-K)*(2-K))
    I=integral(3)-2*integral(2)+integral(1)
    R=256
    I_R=sum((R-abs(i))*(2+i/R)**(-K) for i in range(1-R,R))/R**2
    assert 0 < I-I_R < 0.00001
    print("K = %.2f  2-K = %.2f  I = %.8f  I_256 = %.8f"%(K,2-K,I,I_R))

# Test spectral orientations and filters in a different solvable model.
# Open hard-core hopping -1, N=1. The n=2 states are ordered Slater pairs.
L=12
orb=[[sqrt(2/(L+1))*sin(pi*a*j/(L+1)) for j in range(1,L+1)] for a in range(1,L+1)]
energy=[-2*cos(pi*a/(L+1)) for a in range(1,L+1)]
A=[1,2j,-1]+[0]*(L-3)
B=[0]*(L-3)+[1j,1,2]
def inner(x,y):
    return sum(u.conjugate()*v for u,v in zip(x,y))
def add(f,a,b):
    return sum((orb[a][i]*orb[b][j]-orb[b][i]*orb[a][j])*
               (f[i].conjugate()*orb[0][j]+f[j].conjugate()*orb[0][i])
               for i in range(L) for j in range(i+1,L))
def spectrum(f,g,mu):
    minus=[(mu-energy[0],inner(orb[0],f).conjugate()*inner(orb[0],g))]
    plus=[(energy[a]+energy[b]-energy[0]-mu,add(g,a,b).conjugate()*add(f,a,b))
          for a in range(L) for b in range(a+1,L)]
    return minus,plus
def quad(fun,T,n=1000):
    return T/n*sum(fun((i+0.5)*T/n) for i in range(n))
for mu in [(energy[0]+energy[1])/2,0]:
    m,p=spectrum(A,B,mu)
    C=inner(orb[0],A).conjugate()*inner(orb[0],B)
    assert abs(sum(c for _,c in p)-C)<1e-13
    T=7
    def w(E):
        return 1-2/pi*quad(lambda t:(1-t/T)*sin(t*E)/t,T)
    def weights(f,g):
        return sum(c*w(E) for data in spectrum(f,g,mu) for E,c in data)
    W=weights(A,B)
    for z in [1,1j]:
        h=[a+z*b for a,b in zip(A,B)]
        k=[a-z*b for a,b in zip(A,B)]
        assert abs(weights(h,h)-weights(k,k)-4*(z*W).real)<1e-12
    def comm(t):
        def phase(s):
            return cos(s)+1j*sin(s)
        return sum(c*phase(-E*t) for E,c in m)-sum(c*phase(E*t) for E,c in p)
    corr=quad(lambda t:(1-t/T)*(comm(-t)-comm(t))/(1j*pi*t),T)
    assert abs(2*C-W-corr)<1e-12
    # Gaussian transform at finite energies including negative ones
    for E,c in m+p:
        test=quad(lambda t:exp(-t*t)*sin(t*E)/t,7,300)
        assert abs(2/pi*test-erf(E/2))<1e-13
    print("toy mu = %.8f  oriented weights and signs passed  |2C-W| = %.8g"%(mu,abs(2*C-W)))

# Two-sided residual check with perturbed right-hand side and reference.
for n in range(1,101):
    masses=[1/T,1/T+n/10,1/T+3]
    d=[complex(0.5,i/5) for i in range(3)]
    eta,delta=0.001,0.0001
    dp=[v+eta/2 for v in d]
    mp=[v+delta for v in masses]
    trial=[v/x*(1-n/200) for v,x in zip(dp,mp)]
    norm=lambda u:sqrt(inner(u,u).real)
    mv=[u*v for u,v in zip(mp,trial)]
    h=[u-v for u,v in zip(dp,mv)]
    V=2*inner(dp,trial).real-inner(trial,mv).real
    exact=sum(abs(v)**2/x for v,x in zip(d,masses))
    b=2*eta*norm(trial)+delta*norm(trial)**2
    assert V-b <= exact <= V+b+T*(norm(h)+eta+delta*norm(trial))**2
print("100 perturbed sector-resolvent enclosures passed")
