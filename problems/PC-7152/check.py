"""Two independent small-parameter checks, not an extrapolation of the time limit."""
from itertools import product
from collections import defaultdict
from math import factorial
import numpy as np
from scipy.integrate import quad


def freq(x):
    return 4-np.cos(x)


def occ(x):
    return 1+.4*np.cos(2*x)


def vertex(b):
    v=1
    for i in range(4):
        for j in range(i):
            v=v*(1-np.cos(b[i]+b[j]))
    return v


def short_time(L):
    # Expand the real potential in all signed normal coordinates.
    theta=np.arange(L)*2*np.pi/L
    w=freq(theta)
    n=occ(theta)
    c=defaultdict(float)
    triples=[]
    for x in product(range(L),repeat=3):
        b=np.array((*x,-sum(x)%L))
        if any((b[i]+b[j])%L==0 for i in range(4) for j in range(i)):
            continue
        g=vertex(theta[b])
        if b[0]==0:
            triples.append((g,b[1:]))
        v=g/(24*L*np.sqrt(np.prod(2*w[b])))
        for signs in product((-1,1),repeat=4):
            s=np.zeros(L,dtype=int)
            for i,u in zip(b,signs):
                s[(u*i)%L]+=u
            c[tuple(s)]+=v
    # Independent circular Gaussians. Coefficient of epsilon^2*time^2.
    modal=0.
    for s,v in c.items():
        if s[0]<=0:
            continue
        a=abs(np.array(s))
        moment=np.prod([factorial(int(r))*nn**r for r,nn in zip(a,n)])
        modal+=v*v*s[0]*moment*np.sum(np.array(s)/n)

    # Independent calculation via the nonlinear force on the zero mode.
    # Integrate a degree-six polynomial exactly by four-node Gaussian quadrature.
    C=np.fft.ifft(n/w).real
    cov=C[np.subtract.outer(np.arange(L),np.arange(L))]
    nodes,weights=np.polynomial.hermite_e.hermegauss(4)
    ix=np.array(list(product(range(4),repeat=L)))
    q=nodes[ix]@np.linalg.cholesky(cov).T
    qhat=np.fft.fft(q,axis=1,norm="ortho")
    force=sum(g*np.prod(qhat[:,idx],axis=1) for g,idx in triples)/(6*L)
    assert max(abs(force.imag))<1.e-11
    direct=np.dot(np.prod(weights[ix]/np.sqrt(2*np.pi),axis=1),force.real**2)/(2*w[0])
    assert direct>1e-7 and abs(modal-direct)<1.e-10
    print("L=%d   normal coordinates %.10f   real force %.10f"%(L,modal,direct))


def row(S):
    # Quadrature of the finite-flight row from the unsimplified vertex.
    k=0.
    m=np.arange(608)*2*np.pi/608
    width=32*S
    total=0.
    for start in range(0,width,64):
        P=np.arange(start,start+64)[:,None]*2*np.pi/width
        l=P-k
        u=P-m
        a,b,d,e=map(occ,(k,l,m,u))
        B=d*e*(a+b)-a*b*(d+e)
        G=vertex([k,l,-m,-u])
        V2=G**2/(16*freq(k)*freq(l)*freq(m)*freq(u))
        det=freq(k)+freq(l)-freq(m)-freq(u)
        total+=np.sum(S*np.sinc(det*S/(2*np.pi))**2*V2*B)
    return total/(2*width*len(m))


def limit():
    # Resonance at total pair momentum pi, k=0.
    def f(m):
        a,b=occ(0.),occ(m)
        return abs(np.sin(m))**7*(2*a*b*(b-a))/(15*(16-np.cos(m)**2))
    return quad(f,0.,np.pi,epsabs=1.e-13)[0]/(2*np.pi)


if __name__=="__main__":
    for L in (4,5,6):
        short_time(L)
    ref=limit()
    print("limiting collision at k=0    %.10f"%ref)
    last=10.
    for S in (8,32,128,512):
        x=row(S)
        print("S=%3d   resonant channel %.10f   error %.3g"%(S,x,abs(x-ref)))
        assert abs(x-ref)<last
        last=abs(x-ref)
    assert ref<0 and last<1.e-2*abs(ref)
