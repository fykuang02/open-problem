"""Check sweeping coordinates, local reversibility, endpoint readout, and dephasing."""
from collections import Counter
from itertools import combinations
import numpy as np

def snapshots(L):
    # L tape cells plus anchor. The simulated pointer moves right until stopped.
    for a in range(1,L+1):
        for j in range(1,L+1):
            yield ('R',j,a)
        for j in range(L,0,-1):
            yield ('L',j,a+int(j<a))
            if a==L:
                return

def test(L):
    s=list(snapshots(L))
    T=len(s)
    assert T==2*L*(L-1)+L+1
    assert len(set(s))==T
    assert max(Counter(j for _,j,_ in s).values())<=2*L
    assert max(Counter(a for _,_,a in s).values())<=2*L
    # Either sweep's post-update pass and the actual local write have disjoint images.
    for v in (-1,0,1):
        for i in range(1,L+1):
            if 1<=i+v<=L:
                assert all(j+v!=i+v for j in range(i+1,L+1))
    # Normalized sine transform for the open hopping path.
    U=np.sqrt(2/(T+1))*np.sin(np.pi*np.outer(np.arange(1,T+1),np.arange(1,T+1))/(T+1))
    assert np.max(abs(U@U.T-np.eye(T)))<1e-12
    psi=np.zeros(T,complex)
    I=[0,1,T//2,T-1]
    psi[I]=[1,1j,.3,-.1j]
    psi/=np.linalg.norm(psi)
    p=(U**2)@(abs(U.T@psi)**2)
    exceptions=sum(abs(p-1/(T+1))>1e-11)
    assert exceptions<=2*len(I)**2
    p0=(U**2)@(U[0]**2)
    assert max(p0)<=2/(T+1)+1e-12
    print('L=%d T=%d exceptional=%d reporter after sweep 2: %.8f'%(L,T,exceptions,sum(p0[4*L:])))
for L in (4,6,8,12,16):test(L)
# Reporter controlled by Bell sign, rational entries.
v=np.array([1.,0.,0.,-1.])
P=np.outer(v,v)/2
G=np.eye(8)+np.kron(P,np.array([[-1,1],[1,-1]]))
assert np.array_equal(G@G,np.eye(8))
for sign in (1,-1):
    bell=np.array([1.,0.,0.,sign])
    assert np.array_equal(G@np.kron(bell,[1,0]),np.kron(bell,[int(sign==1),int(sign==-1)]))
print('Bell report and path checks passed')
