"""Direct sector diagonalization. Python >=3.10 and NumPy. No downloaded input."""
import os
for v in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[v]="1"
import numpy as np
from math import comb, sqrt

def run(L,delta,d):
    states = [i for i in range(1<<L) if i.bit_count()==L//2]
    D=len(states)
    assert D==comb(L,L//2)
    pos={x:i for i,x in enumerate(states)}
    H=np.zeros((D,D))
    observables=[np.zeros_like(H),np.zeros_like(H)]
    h=1.e-3
    for i,x in enumerate(states):
        z=[1-2*((x>>j)&1) for j in range(L)]
        observables[0][i,i]=z[L//4-1]
        H[i,i]=d*z[L//2-1]+h*z[0]
        for j in range(L-1):
            H[i,i]+=delta*z[j]*z[j+1]
            if z[j]!=z[j+1]:
                k=pos[x^(3<<j)]
                H[k,i]=2
                if j==3*L//4-1:
                    observables[1][k,i]=2
    E,U=np.linalg.eigh(H)
    e=E-E.mean()
    V=2*L+delta**2*L*(L-2)/(L-1)+h*h+d*d-2*h*d/(L-1)
    assert np.allclose([E.mean(),np.mean(e**2)],[-delta,V],rtol=1e-11)
    for probe,A in enumerate(observables,1):
        M=U.T@A@U
        b=np.diag(M)**2
        W=M**2
        np.fill_diagonal(W,0.)
        # Independent evaluation via the off-diagonal part of W W.
        ww=W@W
        c=(ww.sum()-np.trace(ww))/D
        S=W.sum(axis=1)
        k=S.mean()
        B=0. if probe==1 else -2*delta*(1-3/((L-1)*(L-3)))
        C=e@b/D
        assert abs(e@(S+b)/D-B)<3e-11
        ip=(W**2).sum()/D
        resid=np.mean((S-k-e*(B-C)/V)**2)
        energ=(B-C)**2/V
        assert abs(c-k*k-(resid+energ-ip))<2e-10
        if probe==1:
            assert abs(np.var(b)-np.var(S))<3e-12
        print(f"{L:2} {delta:.2f} {d} {probe}",*(f"{v: .8e}" for v in (
            c/k**2-1,energ/k**2,resid/k**2,ip/k**2,b.mean(),C)))

print("L Delta d probe r-1 projected residual collision m C")
for L in (8,12):
    for delta in (.55,1.1):
        for d in (0,1):
            run(L,delta,d)
for delta in (.55,1.1):
    print("asymptotic coefficient",delta,format(delta**2/(2+delta**2),".10f"))
print("All trace, sector and cactus checks passed.")
