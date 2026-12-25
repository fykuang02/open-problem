"""Finite diagonal-segment replacements and deterministic scale checks."""
from math import log
from random import Random


def lpp(weight,a,b):
    dist={}
    pred={}
    for i in range(a,b+1):
        for j in range(a,b+1):
            v=(i,j)
            if i==j==a:
                dist[v]=weight[v]
                continue
            p=max((x for x in [(i-1,j),(i,j-1)] if x in dist), key=dist.get)
            pred[v]=p
            dist[v]=dist[p]+weight[v]
    v=(b,b)
    path=[v]
    while v in pred:
        v=pred[v]
        path.append(v)
    return dist[b,b],path[::-1]


def replace_check():
    rng=Random(10511)
    count=0
    for n in range(1,26):
        for _ in range(4):
            # Fixed positive integer test weights with nonnegative reinforcement.
            A={(i,j):rng.randrange(1,99) for i in range(n+1) for j in range(n+1)}
            B={p:w+(rng.randrange(40) if p[0]==p[1] else 0) for p,w in A.items()}
            optimal,_=lpp(A,0,n)
            high,path=lpp(B,0,n)
            for m in range(1,n+1):
                total=0
                proxy=path[:]
                for i in range(n//m+1):
                    hits=[a for a,b in path if a==b and a//m==i]
                    if not hits:
                        continue
                    a,b=hits[0],hits[-1]
                    base,segment=lpp(A,a,b)
                    total+=lpp(B,a,b)[0]-base
                    proxy[2*a:2*b+1]=segment
                assert high-sum(A[p] for p in proxy)==total
                assert 0<=high-optimal<=total
                count+=1
    print("Exact replacement tests",count)


def scale_check():
    # Use logarithms of sizes. Discard the downward rounding of the cubes.
    delta=.05
    for A in (1e6,1e7,1e8):
        k=int((1-2*delta)*A/(76*log(A)))
        m=A**.75
        seed=-A+2*log(A)+m*2/3+log(4)
        for j in range(k):
            r=min(m/100,(1-delta)*A-76*j*log(A))
            assert m>.99*(m+r)
            assert seed+r<0
            m+=r
            seed+=log(4)+76*log(A)
        print(f"log(1/eps)={A:g}, steps={k}, normalized log final size={m*log(A)/A**2:.8f}")
    print(f"target for fixed delta={(1-2*delta)/152:.8f}, limiting current coefficient={1/228:.8f}")


if __name__=="__main__":
    replace_check()
    scale_check()
