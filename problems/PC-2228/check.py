import numpy as np
from itertools import product

N=3
z=np.exp(2j*np.pi/N)
x=np.arange(N)
F=z**np.outer(x,x)/np.sqrt(N)
drift=(F*(z**(-x*x)))@F.conj().T
assert np.allclose(abs(drift),1/np.sqrt(N))

def kron(ms):
    v=1
    for m in ms:
        v=np.kron(v,m)
    return v

for L in [3,4,5]:
    states=np.array(list(product(range(N),repeat=L)))
    def local(j,a):
        return z**(2*a*a)*np.exp(1j*(j+1)*np.sin(a+1))
    kick=z**np.sum(states*np.roll(states,-1,axis=1),axis=1)
    for j in range(L):
        kick*=local(j,states[:,j])
    U=kron([drift]*L)*kick
    # W_{a,b} = phase(a) delta_{b,a+s}
    shifts=[(j+1)%N for j in range(L)]
    W=kron([np.roll(np.diag(z**(j*x)),shifts[j],axis=1) for j in range(L)])
    for k in [1,2,3]:
        paths=np.array(list(product(range(N),repeat=k)))
        T=z**(paths@paths.T)/np.sqrt(N**k)
        P=np.eye(N**k)
        for j in range(L):
            phase=z**(j*paths[:,0])
            for t in range(k):
                end=paths[:,t+1] if t+1<k else (paths[:,0]+shifts[j])%N
                phase*=local(j,paths[:,t])*np.sqrt(N)*drift[end,paths[:,t]]
            P=P@(phase[:,None]*T)
        direct=np.trace(np.linalg.matrix_power(U,k)@W)
        assert abs(np.trace(P)-direct)<1e-10
        assert abs(direct)<=N**k+1e-10
    if L==5:
        for r,s in [(1,0),(0,1),(1,1)]:
            O=kron([np.roll(np.diag(z**(r*x)),s,axis=1)]+[np.eye(N)]*(L-1))
            Ot=U.conj().T@U.conj().T@O@U@U
            assert abs(np.vdot(O,Ot))<1e-10
    print("L",L,"three twisted-transfer identities passed")
print("lag-two tests passed, including delayed shift")
