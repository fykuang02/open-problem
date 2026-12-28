"""Exact finite checks and two small floating-point consistency tests."""
from collections import Counter
from cmath import exp
from math import pi,sqrt

def rot(x,L,j=1):
    j%=L
    return ((x<<j)&((1<<L)-1)) | (x>>(L-j))

def shift(w,L,j=1):
    return tuple(rot(x,L,j) for x in w)

def step(w,L):
    x,y=w
    return (y,x^y^rot(y,L))

def power_checks(L):
    # Linear coordinate forms on the two registers.
    a=[1<<i for i in range(L)]
    b=[v<<L for v in a]
    s=a+b
    mask=(1<<L)-1
    def parity_quotient(v):
        if v&1:
            v^=mask
        if (v>>L)&1:
            v^=mask<<L
        return v
    obs=set()
    nullities=[]
    for t in range(2*L):
        obs.update(parity_quotient(x) for x in a)
        for j in range(L):
            if t==0:
                continue
            basis={}
            def reduce_row(z):
                while z and (z.bit_length() in basis):
                    z^=basis[z.bit_length()]
                return z
            for row,k in enumerate(a+b):
                z=reduce_row(k^s[(row//L)*L+(row-j)%L])
                if z:
                    basis[z.bit_length()]=z
            if t!=L:
                assert all(reduce_row(a0^s[(i+L//2)%L])==0 for i,a0 in enumerate(s[:L]))
                assert all(reduce_row(b0^s[L+(i+L//2)%L])==0 for i,b0 in enumerate(s[L:]))
            else:
                nullities.append(2*L-len(basis))
        a,b=b,[x^y^b[i-1] for i,(x,y) in enumerate(zip(a,b))]
    assert a+b==s
    assert 0 not in obs and len(obs)==2*L*L
    assert max(nullities)==3*L//2
    print("L=%2d  distinct nonzero even-sector bits=%5d  maximum nullity at L=%d"
          %(L,len(obs),max(nullities)))

def full_orbits(L):
    even=[x for x in range(1<<L) if x.bit_count()%2==0]
    return [(x,y) for x in even for y in even if (x,y)==min(shift((x,y),L,j) for j in range(L))
            and shift((x,y),L,L//2)!=(x,y)]

def count(x,L,controlled):
    return (x&rot(x,L)).bit_count() if controlled else x.bit_count()

def fixed_traces(L,controlled=False):
    reps=full_orbits(L)
    D=len(reps)
    assert D==(4**(L-1)-4**(L//2))//L
    counts=Counter()
    shorter=Counter()
    for w in reps:
        orbit={shift(w,L,j):j for j in range(L)}
        u=w
        total=0
        for t in range(1,2*L+1):
            u=step(u,L)
            total+=count(u[0],L,controlled)
            if u in orbit:
                assert t in [L,2*L]
                if t==L:
                    assert orbit[u]==L//2
                    shorter[total]+=1
        assert u==w
        counts[total]+=1
    def tr(t):
        if t%L:
            return 0j
        if t%(2*L):
            return -sum(c*exp(1j*n*(t//L)) for n,c in shorter.items())
        return sum(c*exp(1j*n*(t//(2*L))) for n,c in counts.items())
    T=64*L*L
    avg=sum((1-t/T)*abs(tr(t))**2 for t in range(1,T))*2/(T-1)
    if not controlled:
        assert avg>=D**2/(32*L**2)
    print("L=%d D=%d exceptional=%d counts=%d triangular/D^2=%.9f"
          %(L,D,sum(shorter.values()),len(counts),avg/D**2))
    return tr

def check_matrix(controlled):
    # Directly build the transformed primitive momentum block for L=4.
    L=4
    mask=(1<<L)-1
    def move(w,j):
        x,b=shift(w,L,j)
        return (x,min(b,b^mask))
    labels=[(x,b) for x in range(1<<L) if x.bit_count()%2==0 for b in range(1<<(L-1))]
    orb=[w for w in labels if w==min(move(w,j) for j in range(L)) and move(w,L//2)!=w]
    def sign(x):
        return (-1)**x.bit_count()
    def entry(row,col):
        a,d=row
        out=exp(1j*count(a,L,controlled))*sign(d&(a^rot(a,L)))
        h=0j
        for j in range(L):
            x,b=move(col,j)
            h+=(-1j)**j*sign(a&b)*sign(d&x)
        return out*h/sqrt(len(labels))
    U=[[entry(i,j) for j in orb] for i in orb]
    n=len(U)
    assert n==12
    for i in range(n):
        for j in range(n):
            val=sum(x*y.conjugate() for x,y in zip(U[i],U[j]))
            assert abs(val-int(i==j))<1e-12
    def mul(A,B):
        return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
    def trace(A):
        return sum(A[j][j] for j in range(n))
    P=[[abs(e)**2 for e in r] for r in U]
    tr=fixed_traces(L,controlled)
    V=U
    for t in range(1,3*L+1):
        assert abs(trace(V)-tr(t))<1e-10
        V=mul(V,U)
    print("L=4 unitary block passed 12 powers  Tr(P^2)=%.8f"%trace(mul(P,P)))

if __name__=="__main__":
    for L in [8,16,32,64]:
        power_checks(L)
    fixed_traces(8)
    for controlled in [False,True]:
        print('controlled phase',controlled)
        check_matrix(controlled)
