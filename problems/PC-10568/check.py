"""Construct the two transported exchanges and compare with motif predictions."""
import numpy as np
from math import comb
from itertools import product


def build(N,q):
    # E in the Hermitian real-q gauge, and R(u)=1-f(u) E.
    E=np.array([[0,0,0,0],[0,1/q,-1,0],[0,-1,q,0],[0,0,0,0]],complex)
    bond=[np.kron(np.kron(np.eye(2**j),E),np.eye(2**(N-j-2))) for j in range(N-1)]
    unit=np.eye(2**N)
    def R(j,d):
        u=np.exp(2j*np.pi*d/N)
        return unit-(u-1)/(q*u-1/q)*bond[j]
    H=np.zeros_like(unit,dtype=complex)
    for i in range(N-1):
        for j in range(i+1,N):
            L=bond[i]
            for k in range(i+1,j):
                L=R(k,j-k)@L@R(k,k-j)
            T=bond[j-1]
            for k in range(j-2,i-1,-1):
                T=R(k,k+1-i)@T@R(k,i-k-1)
            pot=(2*np.pi/N)**2/((q-1/q)**2+4*np.sin(np.pi*(j-i)/N)**2)
            H+=(L+T)*(pot/2)
    return H


def motifs(N,q):
    num=lambda j:(q**j-q**(-j))/(q-q**-1)
    eps=np.array([(2*np.pi/N)**2*N*num(j)*num(N-j)/(2*num(N)) for j in range(1,N)])
    states=np.array(list(product(range(2),repeat=N)))
    return (states[:,:-1]*(1-states[:,1:]))@eps,states


for N in (4,6):
    for q in (1.5,np.exp(.23j)):
        H=build(N,q)
        en,states=motifs(N,q)
        assert np.max(np.abs(np.sort(np.linalg.eigvals(H).real)-np.sort(en.real)))<1e-7
        ids=np.nonzero(states.sum(axis=1)==N//2)[0]
        A=H[np.ix_(ids,ids)]
        v=q**(states[ids]@np.arange(N))
        assert max(np.linalg.norm(A@v),np.linalg.norm(v@A))<1e-8
        if np.isreal(q):
            assert np.max(abs(H-H.conj().T))<1e-12
            print(f"N={N} real q, trace variance={en.real.var():.8f}")
        else:
            P=np.outer(v,v)/(v@v)
            assert np.linalg.norm(P@P-P)<1e-10
            assert abs(np.linalg.norm(P,2)-comb(N,N//2)/abs(v@v))<1e-9
            print(f"N={N} circle, half sector projection norm={np.linalg.norm(P,2):.8f}")


def large(N,g):
    # Match the variance via 1-dependence, with bounded exponential evaluations.
    j=np.arange(1,N)
    c=np.pi**2/np.sinh(g)
    eps=c/N*np.expm1(-2*g*j)*np.expm1(-2*g*(N-j))/(-np.expm1(-2*g*N))
    v=(3*(eps@eps)-2*(eps[:-1]@eps[1:]))/16
    alpha=np.pi*(np.sqrt(5)-1)/2
    r=np.arange(1,N//2+1)
    logP=sum(np.log((N+1-r)/r)-np.log(abs(np.sin(alpha*(N+1-r))/np.sin(alpha*r))))
    print(f"N={N:5d} scaled variance={16*N*v/c**2:.7f} log(Pnorm)/N={logP/N:.7f}")
for N in (16,64,256,1024,4096):
    large(N,np.log(1.5))
