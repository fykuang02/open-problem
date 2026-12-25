"""Small one-clock matrices, zero flux. Column indices label input states."""
import numpy as np
def build(L,case):
    D=2**L
    a=np.arange(D)
    z=[1-2*((a>>j)&1) for j in range(L)]
    J=np.sqrt(np.arange(2,L+1))/3
    S=np.zeros((L*D,L*D),complex)
    gates=[]
    for j in range(L):
        if case=='glass':
            phase=J[j]*z[j]*z[j+1] if j<L-1 else 0*a
            flip=1<<j
        else:
            phase=J[j-1]*z[j] if j>0 else 0*a
            flip=int(j==0)
        u=np.zeros((D,D),complex)
        u[a^flip,a]=np.exp(-1j*phase)
        gates.append(u)
        S[((j+1)%L)*D+a[:,None],j*D+a]=u
    H=np.eye(L*D)-(S+S.conj().T)/2
    e,U=np.linalg.eigh(H)
    total=0.
    M=7
    for j in range(L):
        row=((j+1)%L)*D+a
        col=j*D+a
        O=np.diag(z[j])
        ob=gates[j]@O@gates[j].conj().T
        c=[]
        for m in range(M):
            weights=np.cos((m*L+1)*np.arccos(np.clip(1-e,-1,1)))
            K=2*(U[row]*weights)@U[col].conj().T
            assert np.max(np.abs(K.conj().T@K-np.eye(D)))<2e-10
            val=np.trace(ob@K@O@K.conj().T).real/D
            target=(-1)**m if case=='glass' or j==0 else 1
            assert abs(val-target)<1e-10
            c.append(val)
        total+=(M*c[0]+2*sum((M-m)*(-1)**m*c[m] for m in range(1,M)))/M**2
    return e,total/L
for L in (3,4,5):
    a,wa=build(L,'glass')
    b,wb=build(L,'impurity')
    assert np.max(abs(a-b))<1e-10
    assert abs(wa-1)<1e-10 and abs(wb-(1+(L-1)/49)/L)<1e-10
    print('L',L,'same spectrum','glass %.8f impurity %.8f'%(wa,wb))
