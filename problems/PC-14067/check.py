"""Independent finite-chain checks for the two transfer bounds (J=1)."""
import os
for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from math import exp, cosh, log

def sectors(L):
    for count in range(2*L+1):
        states=[s for s in range(1<<(2*L)) if s.bit_count()==count]
        where={s:k for k,s in enumerate(states)}
        H=np.zeros((len(states),)*2)
        for i,s in enumerate(states):
            for j in range(2*L-1):
                flip=((s>>j)^(s>>(j+1)))&1
                H[where[s^(flip*3<<j)],i]+=.5
        R=np.array([(s>>L).bit_count()-L/2 for s in states])
        A=np.array([(s&((1<<L)-1)).bit_count()-L/2 for s in states])
        Q=A-R
        current=1j*H*(R[None,:]-R[:,None])
        E,V=np.linalg.eigh(H)
        J=V.T@current@V
        yield Q,R,E,V,J

def trial(L,t,blocks):
    delta=[]; prob=[]; initial=[]; reverse=[]; integrated=[]
    for Q,R,E,V,J in blocks:
        U=(V*np.exp(-1j*t*E))@V.T
        P=abs(U)**2  # final row, initial column
        D=R[:,None]-R[None,:]
        w=E[:,None]-E[None,:]
        integ=t*np.exp(.5j*w*t)*np.sinc(w*t/(2*np.pi))
        diag=((V@(J*integ))*V).sum(axis=1)
        assert np.max(abs(diag-(P*D).sum(axis=0)))<2.e-11
        delta.append(D.ravel())
        prob.append(P.ravel()/4**L)
        initial.append(np.broadcast_to(Q,P.shape).ravel())
        reverse.append(np.broadcast_to(Q[:,None],P.shape).ravel())
        integrated.extend(zip(Q,diag.real))
    D,P,A,B=map(np.concatenate,(delta,prob,initial,reverse))
    assert np.array_equal(2*D,A-B)
    chi=np.sum(P*D**2)
    assert abs(chi-np.sum(P*D*A))<1.e-11
    pure=sum(val for q,val in integrated if q==L)
    assert abs(pure-4**L*np.sum(P*D*(A==L)))<1.e-11
    a=log(2*L**2/chi)
    discrepancy=0
    for h in (.001,.03,.2,.8,2.,5.,9.):
        Z=cosh(h/2)**(2*L)
        direct=np.sum(P*D*np.exp(h*A))/Z
        kernel=np.ones_like(D)
        nz=D!=0
        kernel[nz]=np.sinh(h*D[nz])/(h*D[nz])
        positive=h*np.sum(P*D**2*np.exp(h*(A+B)/2)*kernel)/Z
        flux=sum(val*exp(h*q) for q,val in integrated)/4**L/Z
        discrepancy=max(discrepancy,abs(direct-positive),abs(direct-flux))
        assert discrepancy<1.e-10
        ratio=direct/(h*chi)
        assert log(ratio)>=-L*h*h/4-1.e-9
        assert log(ratio)<=L*h*h*(1+a)/2+1.e-9
        q=1/(1+exp(h))
        assert abs(direct-pure)<=2*L*(1-(1-q)**(2*L))+1.e-10
        assert direct>=(1-q)**(2*L)*pure-L*q-1.e-10
    return chi,pure,discrepancy

times=(.15,.9,2.8,6.)
for L in range(1,6):
    blocks=list(sectors(L))
    results=[trial(L,t,blocks) for t in times]
    print("L =",L,"times =",times)
    for n,title in ((0,"chi "),(1,"pure")):
        print(title," ".join("%.8f"%x[n] for x in results))
    assert max(v[2] for v in results)<1.e-10
print("20 size/time pairs, 7 biases each, all transfer bounds passed.")
print("Current integral, positive kernel and direct transfer agree to 1e-10.")
