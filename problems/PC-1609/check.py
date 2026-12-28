"""Exact two- and three-replica contractions for a Floquet path."""
from itertools import permutations, product
from collections import Counter



def distance(p,r):
    # cycle count of r^{-1} p
    n=len(p)
    return n-sum(i==j for i,j in zip(p,r)) if n<2 else (
        0 if p==r else 1 if sum(i!=j for i,j in zip(p,r))==2 else 2)


def scaled_wg(t,d,q):
    # D = q^2(q^4-1)(q^4-4) times Weingarten function
    n=q*q
    if t==1:return (n*n-1)*(n*n-4)
    if t==2:return [n,-1][d]*(n*n-4)
    return [n*n-2,-n,2][d]


def loops(t,states,marks=()):
    # Each time slice has the incident gates in order on the positive leg
    # and in reverse order on the negative leg. A negative entry is conjugated.
    g=len(states)
    N=2*g*t
    roots=list(range(N))
    def root(i):
        while roots[i]!=i:
            i=roots[i]
        return i
    def join(i,j):
        roots[root(i%N)]=root(j%N)
    for h,(p,r) in enumerate(states):
        for m in range(t):
            u=g*m+h
            # inverse leg gate no. p[m] in product order
            v=g*(t+p[m])+g-1-h
            w=g*(t+r[m])+g-1-h
            join(u,v+1)
            join(u+1,w)
    if len(set(root(m*g) for m in marks))>1:
        return -1
    return len(set(root(i) for i in range(N)))



def mv(M,v):
    return [sum(a*b for a,b in zip(row,v)) for row in M]


def verify(t):
    states=list(product(permutations(range(t)),repeat=2))
    ds=[distance(p,r) for p,r in states]
    end=[loops(t,[s]) for s in states]
    internal=[[loops(t,[s,v]) for v in states] for s in states]
    marked=[[loops(t,[s],(0,j,t)) for s in states] for j in range(t+1)]
    for q in range(2,57):
        D=q*q*(q**4-1)*(q**4-4)
        weights=[scaled_wg(t,d,q) for d in ds]
        T=[[q**m*w for m,w in zip(row,weights)] for row in internal]
        u=[q**m for m in end]
        v=mv(T,u)
        assert mv(T,v)==[q*D*x for x in v]
        for j,row in enumerate(marked):
            n=sum(w*q**s*x for w,s,x in zip(weights,row,v) if s>=0)
            d=q**3*D**2
            if t==1:
                assert n==0
            elif t==2:
                assert n*(q**4-1)==d
            else:
                B=4*(q**4-q*q-3) if j in (0,3) else 2*(q**4-3*q*q-5)
                assert n*(q**4-1)*(q**4-4)*(q*q+1)==d*B
    print(t,'replicas,',len(states),'states, all terminal and marked identities passed at 55 points.')


def mass(s):
    perms=list(permutations(s))
    sign=lambda a: (-1)**sum(x>y for i,x in enumerate(a) for y in a[i+1:])
    out=Counter()
    for a,b in product(perms,repeat=2):
        x,y,z=(c-d for c,d in zip(a,b))
        # exponents (u,v,w) with (u-w,v-u,w-v)=(x,y,z)
        times=sorted([x,x+y,0])
        t=times[2]-times[0]
        j=min(times[1]-times[0],times[2]-times[1])
        out[t,j]+=sign(a)*sign(b)
    return dict(sorted(out.items()))


if __name__=='__main__':
    for t in (1,2,3):
        verify(t)
    m=mass([0,1,2])
    n=mass([0,1,3])
    assert m=={(0,0):6,(1,0):-12,(2,0):-6,(2,1):12}
    assert n=={(0,0):6,(1,0):-6,(2,0):-6,(3,0):-6,(3,1):12}
    print('Six times the weights',m,n)
