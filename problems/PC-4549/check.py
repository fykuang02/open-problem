"""Determinant and dephasing identities for finite periodic cells."""
from itertools import product
import numpy as np

for d,q in [(2,3),(2,4),(3,3)]:
    cell=list(product(range(q),repeat=d))
    index={x:i for i,x in enumerate(cell)}
    Q=len(cell)
    r=q**(d-1)
    ts=[1.+.13*j for j in range(d)]
    def fiber(theta):
        A=np.zeros((Q,Q),complex)
        for i,x in enumerate(cell):
            A[i,i]=.61*np.sin(1+np.prod(np.array(x)+1))
            for j,t in enumerate(ts):
                y=list(x)
                y[j]=(y[j]+1)%q
                k=index[tuple(y)]
                phase=(theta if j==0 else j*.7) if y[j]==0 else 0.
                A[i,k]=t*np.exp(1j*phase)
                A[k,i]=A[i,k].conjugate()
        return A
    M=4*r+3
    theta=2*np.pi*np.arange(M)/M
    vals=np.array([np.linalg.det(fiber(t)-.25*np.eye(Q)) for t in theta])
    lead=np.mean(vals*np.exp(-1j*r*theta))
    err=abs(lead-(-1)**((q-1)*r)*ts[0]**Q)
    assert err<2e-7
    print("dimension",d,"q",q,"extremal coefficient error %.3e"%err)

# Exact characteristic kernel of a triangle supported on [-T,T].
T=12.
x=np.linspace(-T,T,40001)
kernel=(1-abs(x)/T)/T
for y in [.03,.7,1.8]:
    err=abs((x[1]-x[0])*np.sum(kernel*np.cos(y*x))-np.sinc(y*T/(2*np.pi))**2)
    assert err<1e-8
print("Triangle kernel passed.")
