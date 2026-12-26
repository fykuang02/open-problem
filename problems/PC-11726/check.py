"""Identity and path tests. Python 3.10+, NumPy, SciPy."""
import itertools
from functools import lru_cache
import numpy as np
from scipy.linalg import expm

def crossings(w,s):
    return sum((a>s)!=(b>s) for a,b in zip(w,w[1:]+w[:1]))

def turns(w):
    signs=[a>b for a,b in zip(w,w[1:]+w[:1]) if a!=b]
    return max(1,sum(a!=b for a,b in zip(signs,signs[1:]+signs[:1]))//2)

def combinatorics():
    count=0
    for m in range(2,8):
        for row in itertools.product(range(3),repeat=m):
            H=turns(row)
            R=[crossings(row,i) for i in range(2)]
            for cut in range(2):
                if not R[cut]: continue
                cost=0
                for start in range(m):
                    w=row[start:]+row[:start]
                    if (w[0]>cut)!=(w[-1]>cut):
                        a=(cut,)+w
                        assert turns(a)<=H
                        assert [crossings(a,i) for i in range(2)]==R
                        cost+=(m/(m+1))**3
                    for j in range(2,m):
                        b=w[:j]
                        a=(cut,)+w[j:]
                        if (b[0]>cut)==(b[-1]>cut):continue
                        assert turns(a)+turns(b)<=H+1
                        assert all(crossings(a,i)+crossings(b,i)>=R[i] for i in range(2))
                        cost+=(m/(len(a)*len(b)))**3
                        count+=1
                assert cost<=33*R[cut]
    print('split terms passing all cuts and fold count',count)

@lru_cache(None)
def nc(t):
    if not t: return ((),)
    ans=[]
    for selector in itertools.product(range(2),repeat=len(t)-1):
        idx=[0]+[i for i,b in enumerate(selector,1) if b]
        first=tuple(t[i] for i in idx)
        gaps=[nc(t[i+1:j]) for i,j in zip(idx,idx[1:]+[len(t)])]
        for g in itertools.product(*gaps): ans.append((first,)+sum(g,()))
    return tuple(ans)

def kappa(row):
    @lru_cache(None)
    def run(t):
        val=np.trace(np.linalg.multi_dot([row[i] for i in t]) if len(t)>1 else row[t[0]])/len(row[0])
        return val-sum(np.prod([run(b) for b in p]) for p in nc(t) if len(p)>1)
    return run(tuple(range(len(row))))

def rhs(row,labels,W,cut):
    single=split=0j
    for i in range(len(row)):
        v=row[i:]+row[:i]
        flags=[int(t>cut) for t in labels[i:]+labels[:i]]
        if flags[0]!=flags[-1]:single+=(flags[0]-flags[-1])*kappa([W]+v)
        for j in range(2,len(row)):
            if flags[0]!=flags[j-1]:
                split+=(flags[0]-flags[j-1])*kappa(v[:j])*kappa([W]+v[j:])
    return 1j*single,1j*split

I,X,Y,Z=np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])
def rot(a,x):return expm(1j*a*x)
swap=np.eye(4)[[0,2,1,3]]
g=np.kron(rot(X,.41),rot(Y,.67))@swap@rot(np.kron(Z,Z),np.pi/4)
K=np.kron(X,X)+.17*np.kron(Y,Z)
def micro():
    realign=lambda x:x.reshape(2,2,2,2).transpose(0,2,1,3).reshape(4,4)
    assert np.linalg.norm(realign(g).conj().T@realign(g)-np.eye(4))<1e-12
    h=realign(rot(K,.01)@g)
    assert np.linalg.norm(h.conj().T@h-np.eye(4))>.01
    # A four-site ring, one two-layer period, kick the 0,1 gate.
    shift=np.eye(16).reshape(2,2,2,2,16).transpose(3,0,1,2,4).reshape(16,16)
    layers=np.kron(g,g)
    P=layers@shift@layers@shift.T
    W=np.kron(K,np.eye(4))
    for labels,cut in [([0,2,0,1],0),([0,1,3,2,3,0],1),([2,0,1,0,1,0],0)]:
        row=[]
        for j,t in enumerate(labels):
            a=rot(Y,.21+j)@rot(X,j*.32)
            b=rot(X,.4+j)@rot(Y,j*.91)
            M=np.kron(np.kron(a@Z@a.conj().T,b@Z@b.conj().T),np.eye(4))
            U=np.linalg.matrix_power(P,t)
            row.append(U@M@U.conj().T)
        def action(x):
            A=rot(W,x)
            return kappa([A@v@A.conj().T if t>cut else v for v,t in zip(row,labels)])
        e=1e-5
        central=(action(e)-action(-e))/(2*e)
        a,b=rhs(row,labels,W,cut)
        assert abs(central-a-b)<1e-8
        print('times',''.join(map(str,labels)),f'cut {cut}: |insertion|={abs(a):.8f} |split|={abs(b):.8f} |derivative|={abs(central):.8f}')

def window():
    # Two-site interval, interior gate then both exterior connections.
    ext=np.kron(g,g)
    ps=[np.kron(a,b) for a,b in itertools.product([I,X,Y,Z],repeat=2)]
    for eps in (0,.03):
        u=rot(K,eps)@g
        def channel(b):
            y=ext@np.kron(np.kron(I,u@b@u.conj().T),I)@ext.conj().T
            return np.einsum('abcadc->bd',y.reshape(2,4,2,2,4,2))/4
        T=np.array([[np.trace(a@channel(b))/4 for b in ps] for a in ps])
        assert np.linalg.norm(T[1:,1:])<1e-12
    print('two-site window resets with dual exterior for both interior gates')

if __name__=='__main__':
    combinatorics()
    micro()
    window()
