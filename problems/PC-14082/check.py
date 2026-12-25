"""Independent finite-field Lie lower bound. Exact integer entries and residues."""
import numpy as np
import math
from threadpoolctl import threadpool_limits
p=1009

def size(t):
    n=2**t
    x=np.arange(n)
    w=np.array([(-1)**(((int(j)^((int(j)>>1)|((int(j)&1)<<(t-1)))).bit_count())//2) for j in x])
    s=np.zeros((n,n),dtype=np.int64)
    for j in range(t):
        idx=x[x&(1<<j)==0]
        s[idx,idx^(1<<j)]=1
    h=w[:,None]*s*w
    # Commutators with S+, S-, W S+ W, W S- W. Closure by Jacobi.
    G=[s,s.T,h,h.T]
    rows=[];basis=[];pivots=[]
    def add(a):
        b=a.ravel().copy()%p
        for i,r in zip(pivots,rows):
            if b[i]%p:b-=int(b[i]%p)*r
        b%=p
        nz=np.flatnonzero(b)
        if nz.size:
            i=nz[0];b=(b*pow(int(b[i]),-1,p))%p
            pivots.append(i);rows.append(b);basis.append(b.reshape(n,n))
    for g in G:add(g)
    for a in basis:
        for g in G:add(a@g-g@a)
    return len(rows)


from functools import lru_cache
from math import comb
@lru_cache(None)
def f(shape):
    if not shape:return 1
    return sum(f(tuple(j for j in shape[:k]+(a-1,)+shape[k+1:] if j))
               for k,a in enumerate(shape) if k==len(shape)-1 or a>shape[k+1])

def parts(r,b,d):
    if r==0:yield ()
    if d==0:return
    for j in range(1,min(r,b)+1):
        for s in parts(r-j,j,d-1):yield (j,)+s

def orth(d,sgn,r):
    a=sum(f(s) for s in parts(r,r,d) if all(x%2==0 for x in s))
    b=sum(f(s) for s in parts(r,r,d) if len(s)==d and all(x%2 for x in s))
    return a+sgn*b

blocks={2: [(3,1,-1),(1,1,-1)],
        4: [(6,1,-1),(3,2,-1),(3,1,1),(1,1,-1)],
        6: [(13,1,1),(1,1,1),(9,2,-1),(11,2,-1),(3,1,1),(6,1,-1),(1,1,-1)]}

def invariants(t,k,odd):
    a=[1]+[0]*k
    for d,w,sgn in blocks[t]:
        b=[orth(d,sgn if odd else 1,j)*w**j for j in range(k+1)]
        a=[sum(comb(i,j)*a[i-j]*b[j] for j in range(i+1)) for i in range(k+1)]
    return a[::2]
def table(t):
    # Traces and W=- multiplicities of dihedral blocks by enumerating fixed words.
    h=t//2
    data=[]
    for k,s in [(0,1),(0,-1)]+[(j,0) for j in range(1,h)]+[(h,1),(h,-1)]:
        def multiplicity(minus):
            total=0
            for j in range(t):
                for flip in range(int(s!=0)+1):
                    n=0
                    for x in range(1<<t):
                        y=int(f'{x:0{t}b}'[::-1],2) if flip else x
                        z=((y>>j)|(y<<(t-j)))%2**t
                        neg=((x^((x>>1)|((x&1)<<(t-1)))).bit_count()//2)%2
                        if z==x and (not minus or neg):n+=1
                    # Represent twice the real character for t=2,4,6.
                    total+=n*round(2*math.cos(2*math.pi*k*j/t))*(s if flip else 1)
            den=2*t*(2 if s else 1)
            assert total%den==0
            return total//den
        data.append((k,s,multiplicity(False),multiplicity(True)))
    return data
def sector0333():
    # Integer tensors on 6-spin words. Verify each constituent of the seven
    # mutually orthogonal tensors before taking their tensor products.
    import numpy as np
    I=np.eye(64,dtype=np.int64)
    T=I[:,[(x>>1)|((x&1)<<5) for x in range(64)]]
    F=I[:,[int(f'{x:06b}'[::-1],2) for x in range(64)]]
    W=np.diag([(-1)**((x^((x>>1)|((x&1)<<5))).bit_count()//2) for x in range(64)])
    J=I[:,::-1]@np.diag([(-1)**x.bit_count() for x in range(64)])
    E=np.zeros_like(I)
    for x in range(64):
        for i in range(6):
            if x&(1<<i): E[x^(1<<i),x]=1
    def project(t,r):
        return sum(np.linalg.matrix_power(t*T,j) for j in range(6))@(I+r*F)
    zero=project(1,-1)
    z=zero[:,np.argmax(np.diag(zero))]
    s=np.array([(-1)**(x>>3).bit_count() if (x&7)^(x>>3)==7 else 0 for x in range(64)])
    for u,t in [(z,1),(s,-1)]:
        assert u@u>0 and np.array_equal(T@u,t*u) and np.array_equal(W@u,t*u)
        assert not np.any(E@u) and not np.any(E.T@u)
    P,Q=2*project(-1,1),2*project(-1,-1)-3*np.outer(s,s)
    assert not np.any(P@Q)
    for B,d in [(P,3),(Q,6)]:
        assert np.trace(B)==24*d and np.array_equal(B@B,24*B)
        D=B@J
        assert not np.any(D@s) and not np.any(s@D)
        assert np.array_equal(T@D,-D) and np.array_equal(D@T.T,-D)
        assert np.array_equal(W@D@W.T,D)
        for R in (E,E.T):assert not np.any(R@D+D@R.T)
    print('sector (0,3,3,3): two invariant metrics of ranks 3 and 6, one negative singleton, 7 orthogonal negative tensors')
if __name__=='__main__':
    with threadpool_limits(limits=1):
        sector0333()
        for t in (2,4,6):
            rank=size(t)
            assert rank==sum(d*(d-1)//2 for d,w,sgn in blocks[t])
            assert sum(d*w for d,w,sgn in blocks[t])==2**t
            print("t",t,"Lie rank",rank,"(k,reflection,dimension,minus)",table(t))
            even=invariants(t,10,False);odd=invariants(t,10,True)
            print('even L',even,'odd L',odd)
            print('minus modes',[(x-y)//2 for x,y in zip(even,odd)])
        for t in (8,16,32,64):
            a=2**(t-1)//t;d=(2**t-2**(t//2))//t
            j=4
            while j<t:
                b=(2**j-2**(j//2))//j;a+=b;d+=b;j*=2
            assert a%2
            print('power of two',t,'k',t//4,'dimension',d,'W=+1 rank',a)
