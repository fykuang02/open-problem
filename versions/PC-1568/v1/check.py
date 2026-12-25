"""Deterministic Laurent readout and Lax derivative checks."""
import numpy as np
for N in (3,7,12):
    h=1/N
    j=np.arange(N)
    u=h*(.3+.17*np.sin(2*j)+.22j*np.cos(.3*j))
    r=-u.conj()
    du=1j/h**2*((1+abs(u)**2)*(np.roll(u,-1)+np.roll(u,1))-2*u)
    zeta=np.exp(2j*np.pi*np.arange(4*N+1)/(4*N+1))
    vals=[]
    err=0.
    for z in zeta:
        M=np.eye(2,dtype=complex)
        dM=M*0
        for x,y,k in zip(u,r,du):
            U=np.array([[z,x],[y,1/z]])
            dU=np.array([[0,k],[-k.conjugate(),0]])
            dM,M=dU@M+U@dM,U@M
        B=np.array([[z*z-1-u[0]*r[-1],z*u[0]-u[-1]/z],
                    [z*r[-1]-r[0]/z,1-z**(-2)+u[-1]*r[0]]])
        err=max(err,np.max(abs(dM-1j/h**2*(B@M-M@B))))
        vals.append(M)
    C=np.fft.fft(vals,axis=0)/len(vals)
    inv=max(abs(C[N-1,0,1]-u[0]),abs(C[1-N,0,1]-u[-1]),
            abs(C[N-1,1,0]-r[-1]),abs(C[1-N,1,0]-r[0]))
    assert inv<1e-11 and err<1e-10
    print("N",N,"readout error %.2e Lax error %.2e"%(inv,err))
