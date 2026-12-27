"""Check the digital filters and integrate event probabilities via a Sylvester solve."""
import numpy as np
from scipy.linalg import solve_sylvester
from itertools import product

I=np.eye(3)
a=np.diag(np.sqrt([1.,2.]),1)
T=np.kron(a,a.T)+np.kron(a.T,a)
S=np.diag([1.,1.,-1.])
p=np.diag([1.,-1.,1.])
X=np.array([[0,1],[1,0]])
Z=np.diag([1,-1])
for side in (0,1):
    O=np.zeros_like(T)
    for i,j in product((0,1),repeat=2):
        U=np.kron([I,S][i],[I,S][j])
        O+=(-1)**((i,j)[side])*U@T@U/4
    expected=np.zeros_like(O)
    k=(6,2)[side]
    expected[k,4]=expected[4,k]=np.sqrt(2.)
    assert np.allclose(O,expected)
    for P in [np.kron(p,I),np.kron(I,p)]:
        G=np.kron(P,X)
        H=np.kron(O,Z)
        assert np.allclose(G@H,H@G)
print('two signed transition filters and endpoint Gauss commutators passed')

n=64
idx=np.fft.fftfreq(n,d=1/n)
F=np.exp(2j*np.pi*idx[:,None]*np.arange(n)[None,:]/n)/n
for l,r,Delta,g in [(1.,.3,.7,1.5),(.6,1.8,-.2,2.1)]:
    Q=l+r*np.exp(2j*np.pi*np.arange(n)/n)
    A=[-1j*np.array([[0,q.conjugate()],[q,Delta-1j*g/2]]) for q in Q]
    kernel=[]
    for start in (0,1):
        seed=np.diag([1-start,start])
        overlap=np.empty((n,n),complex)
        for i,j in product(range(n),repeat=2):
            overlap[i,j]=g*solve_sylvester(A[i],A[j].conj().T,-seed)[1,1]
        kernel.append(overlap.copy())
        prob=np.diag(F@overlap@F.conj().T).real
        assert min(prob)>-1e-12 and abs(sum(prob)-1)<1e-9
        m=-idx@prob
        assert abs(m-((r>l) and start==0))<1e-7
        if start:
            assert abs((idx**2)@prob-4*min(l,r)**2/g**2)<1e-6
        print('l,r',l,r,'start','DB'[start],'mean',round(abs(float(m)),6),
              'variance',round(float((idx**2)@prob-m*m),6))

    # Equal g, same no-event propagator. Local monitoring measures position,
    # collective monitoring preserves the lossy-sector momentum kernel.
    for p in (.2,.55):
        local=[] 
        for K in kernel:
            prob=np.diag(F@K@F.conj().T).real
            local.append(np.fft.fft(prob))
        loc=np.fft.ifft((1-p)*local[0]/(1-p*local[1])).real
        col=np.diag(F@((1-p)*kernel[0]/(1-p*kernel[1]))@F.conj().T).real
        for y in (loc,col):
            assert min(y)>-1e-12 and abs(sum(y)-1)<1e-9
        err=[abs((idx**j)@(loc-col)) for j in (1,2)]
        print("monitor fraction",p,"first two raw moment differences < 1e-5",max(err)<1e-5,
              "distribution L1",round(np.linalg.norm(loc-col,1),6))
        assert max(err)<1e-5
