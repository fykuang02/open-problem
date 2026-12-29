import numpy as np
X=np.array([[0.,1],[1,0]])
Z=np.diag([1.,-1])
a=np.array([[0.,1],[0,0]])
I=np.eye(2)
tensor=np.kron
A=tensor(a,I)
B=tensor(I,a)
def commutator(P,Q):
    return P@Q-Q@P
def C(P,Q):
    return np.linalg.norm(commutator(P,Q),'fro')**2/4
def check(H,h,t0):
    E,V=np.linalg.eigh(H)
    assert h*np.ptp(E)<np.pi
    r=12
    samples=[]
    for j in range(2*r+1):
        U=(V*np.exp(1j*E*(t0+j*h)))@V.T
        P=U@A@U.conj().T
        tests=C(P,B.conj().T)-C(P,B)
        two=np.trace(commutator(P.conj().T,P)@commutator(B.conj().T,B))/4
        assert abs(tests-two)<1.e-12
        samples.append(tests)
    G=np.diff(samples)
    ind=np.add.outer(np.arange(r),np.arange(r))
    first,second=G[ind],G[ind+1]
    assert np.linalg.svd(first,compute_uv=False)[-1]>1.e-9
    got=np.sort(np.angle(np.linalg.eigvals(np.linalg.solve(first,second)))/h)
    want=np.sort([x-y for x in E for y in E if x!=y])
    assert np.max(abs(got-want))<1.e-7
    for t in (0.5,4.5,23.4):
        assert abs(4+sum(np.exp(1j*t*got))-abs(sum(np.exp(1j*t*E)))**2)<1.e-5
    print("ordered gaps",len(got),"round-trip error < 1e-7")
H=tensor(0.55*Z+0.8*X,I)+tensor(I,0.93*Z+0.48*X)+0.7*tensor(Z,Z)
check(H,0.57,0.73)
# A product Hamiltonian forces zero response of the separated probes.
for t in [0.1,1,4]:
    U=tensor(np.cos(t)*I+1j*np.sin(t)*X,np.diag(np.exp(1j*t*np.array([1,-1]))))
    assert C(U@A@U.conj().T,B)<1.e-25
print("uncoupled chain abstains")
