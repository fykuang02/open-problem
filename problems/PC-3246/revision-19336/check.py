"""Check the interacting force identity and the free-particle response."""
from math import exp, cosh, sinh
import numpy as np

# Torus equilibrium quadrature for two particles.
x=2*np.pi*np.arange(180)/180
r=x[:,None]-x[None,:]
for g in (-3.,.5,2.):
    weights=np.exp(-g*np.cos(r))
    weights/=weights.sum()
    for q in (1,2,4):
        V=np.cos(q*x[:,None])+np.cos(q*x[None,:])
        LV=-q*q*V-g*q*np.sin(r)*(np.sin(q*x[:,None])-np.sin(q*x[None,:]))
        lhs=np.sum(weights*LV**2)
        rhs=q**4+np.sum(weights*(1-np.cos(q*r))*q*q*(-g*np.cos(r)))
        assert abs(lhs-rhs)<1e-10
    print('torus force identity at interaction cosine coefficient',g,'passed')

# Duhamel differentiation in a free one-particle Fourier basis.
# The static drift maps mode p to p-q with coefficient q*p/sqrt(2)
# in units D=1. Include the derivative of the initial density.
for k,t in [(1,.4),(2,.3),(3,.07)]:
    for q in [0.125, .5, 1, 2, 4]:
        z=k*q*t
        base=exp(-t*(k*k+q*q/4))
        b=base*cosh(z)
        B=(1+exp(-q*q*t))/2
        G=(1+exp(-4*t*k*k))/2
        C=b+base*t*q*q/2*sinh(z)/z
        integral=0
        for p in (q/2+k,q/2-k):
            a=p*p
            d=(p-q)**2
            integral+=0.5*q*p*(exp(-t*d)-exp(-t*a))/(a-d)
        assert abs(C-b-integral)<1e-12
        H=1+t*q*q/2-1/B
        assert (C-b/B)**2<=H*(G-b*b/B)+1e-12
        assert H<=t*t*q**4/4-(1-exp(-q*q*t))**2/(4*B)+1e-12
    print('response derivative and two inequalities passed at k, t',k,t)

# PC-3246 revision: independent free-gas checks, D=1.
from itertools import product

def exact_phase(N, t, initial, final):
    # Independent uniform initial phases, then independent Brownian increments.
    total=[0]*N
    end=[0]*N
    for j,a in initial:
        total[j]+=a
    for j,a in final:
        total[j]+=a
        end[j]+=a
    if any(total):
        return 0.
    return exp(-t*sum(a*a for a in end))

def free_pair(N, t, q, k):
    # G,b,C for one unnormalized real density product at p+r=q.
    p,r=q/2+k,q/2-k
    assert p*r*q*k != 0
    a,d=exp(-t*p*p),exp(-t*r*r)
    u=(a+d)/2
    I=(d-a)/(p*p-r*r)
    c=u+q*q*I/2
    # Linear-response derivative via initial Gibbs term and drift insertion.
    assert abs(c-(a+p*q*I))<2e-14
    return N*N/2,(N/2)**.5*u,(N/2)**.5*c

for N in (2,10,50):
    q,t,k=2,.3,2
    G,b,C=free_pair(N,t,q,k)
    B=(1+exp(-q*q*t))/2
    frac=b*b/(B*G)
    assert abs(N*frac-.250886)<1e-6
    print("single k",N,"G",G,"b",round(b,6),"projection",round(frac,6),
          "N times projection",round(N*frac,6))

# Enumerate all labels to check the direct, exchanged and one-label terms.
q,t=2,.3
modes=(-3,-2,2,3)
weights=(.43,.79,.79,.43)
for N in (1,2,4):
    size=2*np.pi
    E=np.zeros((4,4))
    mixed=0.
    for a,k in enumerate(modes):
        p,r=q/2+k,q/2-k
        for h,l in enumerate(modes):
            P,R=q/2+l,q/2-l
            E[a,h]=sum(exact_phase(N,t,((j,r),(m,-R)),((i,p),(u,-P)))
                       for i,j,u,m in product(range(N),repeat=4))
            direct=float(k==l)
            exchange=float(k==-l)*exp(-t*(p*p+r*r))
            expected=N*exp(-t*(k-l)**2)+N*(N-1)*(direct+exchange)
            assert abs(E[a,h]-expected)<1e-12
        # Re(Y) times U_e has the opposite-sign endpoint Fourier terms only.
        mixed_k=sum(exact_phase(N,t,((j,r),(m,-q)),((i,p),))+
                    exact_phase(N,t,((j,r),),((i,p),(m,-q)))
                    for i,j,m in product(range(N),repeat=3))*(2/N)**.5/4
        G,b,C=free_pair(N,t,q,k)
        assert abs(b-mixed_k)<1e-13 and abs(G-E[a,a]/2)<1e-13
        mixed+=weights[a]*mixed_k*(2/N)**.5/size
    k=np.array(modes)
    w=np.array(weights)
    b0=np.sum(w*(np.exp(-t*(k+q/2)**2)+np.exp(-t*(k-q/2)**2)))/(2*size)
    double=w@np.exp(-t*(k[:,None]-k[None,:])**2)@w
    V=(double+(N-1)*np.sum(w*w*(1+np.exp(-2*t*(k*k+q*q/4)))))/size**2
    assert abs(mixed-b0)<1e-13 and abs(w@E@w/(N*size**2)-V)<1e-13
print("all four-mode Fourier moments from particle labels passed at N=1,2,4")

# Thermodynamic check for a smooth annular weight in one dimension.
# |box|=2*pi*L, N=L. q/2 is reciprocal on each torus.
def stats(k,measure,q,nu):
    w=np.exp(-1/((abs(k)-1)*(3-abs(k))))
    wk=w*measure
    S=wk@np.exp(-t*(k[:,None]-k[None,:])**2)@wk
    S+=nu*np.sum(wk*w*(1+np.exp(-2*t*(k*k+q*q/4))))
    a=(k+q/2)**2
    d=(k-q/2)**2
    u=np.exp(-t*a)
    v=np.exp(-t*d)
    J=(v-u)/(a-d)
    return np.array([S,wk@((u+v)/2),wk@(u+q*(k+q/2)*J)])

q=.5
z,w=np.polynomial.legendre.leggauss(108)
reference=stats(np.r_[z-2,z+2],np.r_[w,w]/(2*np.pi),q,1/(2*np.pi))
G,b,C=reference
B=(1+exp(-q*q*t))/2
H=1+t*q*q/2-1/B
assert G>0 and 0<b*b/(G*B)<1 and (C-b/B)**2<=H*(G-b*b/B)+1e-13
print("window continuum G,b,C",*(round(float(x),8) for x in reference),
      "projection",round(float(b*b/(G*B)),8))
errors=[]
for L in (16,64,256):
    k=np.arange(L+1,3*L)/L
    vec=stats(np.r_[-k,k],1/(2*np.pi*L),q,(L-1)/(2*np.pi*L))
    errors.append(float(np.max(abs(vec-reference))))
assert errors[0]>errors[1]>errors[2] and errors[2]<.0001
print("max error at L=16,64,256",*(f"{x:.7g}" for x in errors))
