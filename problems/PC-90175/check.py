"""Two-ended chain rule with a non-Markov readout, and periodic entropy."""
import numpy as np
from functools import lru_cache

def test(n):
    # Latent independent Bernoulli spins, observed through noisy neighboring XOR.
    prob=np.array([.7,.3])
    phase=np.array([[0,1],[1,0]])
    T=np.stack([prob[:,None]*np.where(phase==x,.93,.07) for x in [0,1]])
    base=np.eye(2)[None,:,:]
    for j in range(n):
        base=(base[:,None]@T[None]).reshape(-1,2,2)
    p=np.trace(base,axis1=1,axis2=2).reshape((2,)*n)
    assert np.min(p)>0 and abs(p.sum()-1)<1e-12
    @lru_cache(None)
    def H(indices):
        w=p.sum(axis=tuple(j for j in range(n) if j not in indices))
        return -(w*np.log(w)).sum()
    def cmi(A,C,U):
        return H(A|U)+H(C|U)-H(U)-H(A|C|U)
    def order(seq):
        q=list(seq)
        while q:
            yield q.pop(0)
            if q:yield q.pop()
    w=n//4
    A,B,C,D=[frozenset(range(i*w,(i+1)*w)) for i in range(4)]
    total=0;left=set()
    for i,x in enumerate(order(sorted(A))):
        right=set()
        for j,y in enumerate(order(sorted(C))):
            U=B|D|left|right
            assert min(sum(z in U for z in range(x+1,y)),
                       sum(z in U for z in [*range(y+1,n),*range(x)]))>=w+i//2+j//2
            val=cmi(frozenset([x]),frozenset([y]),U)
            assert val>-2e-13
            total+=val
            right.add(y)
        left.add(x)
    assert abs(total-cmi(A,C,B|D))<2e-12
    print("N",n,"two-buffer CMI %.8g"%total)

for n in (8,12,16):test(n)
# For the nearest-neighbor Ising measure, compute H_N - N h using transfer eigenvalues.
J=.65
u=np.tanh(J)
for n in (8,16,32):
    rem=np.log1p(u**n)-J*n*u**(n-1)*(1-u*u)/(1+u**n)
    assert abs(rem)<5*n*u**n
    print("Ising N",n,"entropy defect %.9g"%rem)
