"""Tail checks, mpmath only. Bit 0 is the left end."""
from itertools import product
import mpmath as mp

mp.mp.dps = 75
one = mp.mpf(1)


def block(L, states, W):
    b = [mp.sin(3*i+1) for i in range(L)]
    A = mp.zeros(len(states))
    for a,x in enumerate(states):
        A[a,a] = W*sum(v*h for v,h in zip(x,b))
        for i in range(L-1):
            A[a,a] += (2*x[i]-1)*(2*x[i+1]-1)*one/4
            if x[i]!=x[i+1]:
                y = x[:i] + (x[i+1],x[i]) + x[i+2:]
                A[a,states.index(y)] = one/2
    return A, b


def entropy(ps):
    return -sum(t*mp.log(t) for t in ps if t>0)


def end_info(L,W):
    st = [s for s in product(range(2),repeat=L) if sum(s)==L//2]
    A,b = block(L,st,W)
    _,U = mp.eigsy(A)
    info = []
    for k in range(len(st)):
        v = dict(zip(st,U[:,k]))
        p = [mp.mpf(0)]*4
        c = 0
        for s,a in v.items():
            p[2*s[0]+s[-1]] += a*a
            if s[0]==1 and s[-1]==0:
                c += a*v[(0,)+s[1:-1]+(1,)]
        r = mp.hypot(p[2]-p[1],2*c)
        info.append(entropy([p[0]+p[1],p[2]+p[3]])+
                    entropy([p[0]+p[2],p[1]+p[3]])-
                    entropy([p[0],p[3],(p[1]+p[2]+r)/2,(p[1]+p[2]-r)/2]))
        s = max(v,key=lambda s: abs(v[s]))
        lead = sum(1/mp.fprod(b[i]-b[j] for j in range(L) if i!=j)
                   for i in range(L) if s[i])
        assert abs(abs(c*(2*W)**(L-1)/lead)-1)<mp.mpf('.08')
    return max(info)


def population(L,W):
    st = list(product(range(2),repeat=L))
    H,b = block(L,st,W)
    _,U = mp.eigsy(H)
    n = len(st)
    I = mp.eye(n)
    R = mp.zeros(n)
    Z = mp.zeros(n)
    for k,s in enumerate(st):
        Z[k,k] = 2*s[0]-1
        if s[0]==0:
            R[st.index((1,)+s[1:]),k] = 1
    A = U.T*R*U
    B = U.T*Z*U
    G = 3*I
    for i,j in product(range(n),repeat=2):
        G[i,j] -= 2*(A[i,j]**2 + A[j,i]**2) + B[i,j]**2
    gaps = mp.eigsy(G,eigvals_only=True)
    assert abs(gaps[0])<mp.mpf('1e-60')
    return gaps[1]


print("L observable log2[Q(W)/Q(2W)], W=10000, tail exponent")
for L,func in [(4,end_info),(6,end_info),(3,population),(4,population)]:
    exponent = 2*(L-1-(L//4 if func is end_info else 0))
    slope = mp.log(func(L,10000)/func(L,20000),2)
    print(L,func.__name__,mp.nstr(slope,9),exponent)
    assert abs(slope-exponent)<mp.mpf('.3')
