from itertools import product
from collections import Counter
from fractions import Fraction
def test_paths(lists):
    n=len(lists)
    words=[a for a in product(*lists) if all(a[i]!=a[i-1] for i in range(n))]
    seen=set()
    for a,b in product(words,repeat=2):
        y=list(a)
        for j in range(n):
            moves=[]
            for i in sorted(((j-1)%n,(j+1)%n)):
                if y[i]==b[j]:
                    c=min(set(lists[i])-{b[j],y[i-1],y[(i+1)%n]})
                    moves.append((i,c,tuple(y)))
                    y[i]=c
            if y[j]!=b[j]:
                moves.append((j,b[j],tuple(y)))
                y[j]=b[j]
            for k,(i,c,z) in enumerate(moves):
                aux=list(a[:j]+b[j:])
                saved=[]
                for u in sorted({j,n-1}):
                    saved.append(aux[u])
                    aux[u]=min(set(lists[u])-{aux[u-1],aux[(u+1)%n]})
                assert all(aux[u]!=aux[u-1] for u in range(n))
                sig=(z,i,c,j,k,tuple(aux),tuple(saved),a[j:j+2],a[-1])
                assert sig not in seen
                seen.add(sig)
        assert tuple(y)==b
    print("length",n,"strings",len(words),"encoded steps",len(seen))
test_paths([range(4)]*3)
test_paths([range(1,5),range(4),range(4),range(1,5)])
edges=[(0,1),(1,2),(2,0),(0,3),(3,4),(4,0)]
def kernel(col):
    left={i for i,c in enumerate(col) if c<2}
    comp=[]
    while left:
        block={left.pop()}
        while True:
            adj={i for i in left if any(set(edges[i])&set(edges[k]) for k in block)}
            if not adj:break
            block|=adj
            left-=adj
        comp.append(block)
    out=Counter()
    for flips in product(range(2),repeat=len(comp)):
        b=list(col)
        for flip,block in zip(flips,comp):
            if flip:
                for k in block:b[k]=1-b[k]
        out[tuple(b[:3])]+=Fraction(1,2**len(comp))
    return out
count=0
for col in product(range(6),repeat=6):
    if len({col[k] for k in (0,2,3,5)})!=4:continue
    if len(set(col[:3]))!=3 or len(set(col[3:]))!=3:continue
    assert kernel(col)==kernel(col[:3])
    count+=1
print("two triangles, projected kernels agree",count)
