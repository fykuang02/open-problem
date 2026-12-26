"""Orbit formula and first derivatives versus the independent brickwork matrix."""
import numpy as np
from math import comb


def cycles(L,K):
    N=L+1
    D=2**L
    xs=np.arange(D)[:,None]>>np.arange(L-1,-1,-1)&1
    b=np.column_stack([np.ones(D,int),(-1)**np.cumsum(xs,axis=1)])
    M=b.sum(axis=1)
    F=M*M-N-(b*np.roll(b,1,axis=1)).sum(axis=1)
    f=b[:,0]*(M-b[:,0]-(b[:,1]+b[:,-1])/2)
    nxt=2*(np.arange(D)%(D//2))+(xs.sum(axis=1)%2)
    U=np.zeros((D,D),complex)
    U[nxt,np.arange(D)]=np.exp(-1j*np.pi*K*f)
    # Eigenvectors and spectral labels from binary necklaces.
    unseen=set(range(D))
    groups={}
    from collections import Counter
    off=Counter()
    while unseen:
        i=min(unseen)
        orb=[i]
        unseen.remove(i)
        while nxt[orb[-1]]!=i:
            orb.append(nxt[orb[-1]])
            unseen.remove(orb[-1])
        d=len(orb)
        assert N%d==0 and abs(np.sum(f[orb])-F[i]*d/N)<1e-12
        if abs(M[i])>1:off[(int(F[i]),d)]+=1
        for j in range(d):
            lam=np.exp(-1j*np.pi*K*F[i]/N+2j*np.pi*j/d)
            v=np.zeros(D,complex)
            v[i]=1/np.sqrt(d)
            for x in orb[:-1]:
                v[nxt[x]]=U[nxt[x],x]*v[x]/lam
            groups.setdefault((int(F[i]),j*N//d),[]).append((lam,v))
    if L==8:
        assert off=={(-5,9):1,(-1,9):5,(3,9):3,(11,9):1,(15,9):3,(35,9):1,(3,3):1,(63,1):1}
    y=np.array([[0,-1j],[1j,0]])
    Y1=np.kron(y,np.eye(D//2))
    YL=np.kron(np.eye(D//2),y)
    G=U.T.conj()@YL@U-Y1
    angles=[]
    speeds=[]
    for group in groups.values():
        lam=group[0][0]
        V=np.column_stack([pair[1] for pair in group])
        assert np.max(abs(U@V-lam*V))<1e-10
        z=np.linalg.eigvalsh(V.T.conj()@G@V)
        speeds.extend(z)
        angles.extend(np.angle(lam*np.exp(-1j*1e-5*z)))
    h=L//2
    target=4*comb(N,h)*(h+1)*h/(2*h-1)/N**2
    assert abs(sum(x*x for x in speeds)-target)<1e-9
    rank=sum(abs(v)>1e-8 for v in speeds)
    assert rank<=comb(N,h)
    return np.sort(np.mod(np.array(angles)+.314,2*np.pi)),len(groups),rank,target


def brick(L,K,theta):
    # Construct each gate from its action on two input bits.
    c,s=np.cos(theta),np.sin(theta)
    v=np.array([[c,-s],[s,c]])
    d=np.diag(np.exp(-1j*np.pi*K*np.array([1,-1])))
    x=np.array([[0.,1.],[1.,0.]])
    G=np.zeros((4,4),complex)
    for a,u in enumerate((d,x)):
        G[2*a:2*a+2,a::2]=v@u@v.T
    U=np.eye(2**L,dtype=complex)
    for parity in (0,1):
        for j in range(parity,L-1,2):
            U=np.kron(np.kron(np.eye(2**j),G),np.eye(2**(L-j-2)))@U
    lamb=np.linalg.eigvals(U)
    return np.sort(np.mod(np.angle(lamb)+.314,2*np.pi))


for K in (np.log(2),(1+np.sqrt(5))/2):
    for L in (4,6,8,10):
        angles,ng,rank,second=cycles(L,K)
        th=1e-5
        truth=brick(L,K,th)
        assert np.max(np.abs(truth-angles))<150*th**2
        # Count multiplicities within each predicted slope cluster.
        slopesame=sum(np.diff(angles)<1.e-12)
        print(f"K={K:.8f} L={L:2d} dim={2**L} initial repeats={2**L-ng} rank={rank} equal slopes={slopesame} sumsq={second:.8f}")
        if L==8:
            for eps in (1.e-4,1.e-3,1.e-2):
                gaps=np.diff(brick(L,K,eps))
                print(f"  theta={eps:g} below theta^2: {sum(gaps<eps**2)}, below 20 theta^2: {sum(gaps<20*eps**2)}")
            u=brick(L,K,.01)
            gaps=np.diff(np.r_[u,u[0]+2*np.pi])
            r=np.minimum(gaps,np.roll(gaps,-1))/np.maximum(gaps,np.roll(gaps,-1))
            print(f"  theta=.01 circular fraction r<.05={np.mean(r<.05):.6f}")
