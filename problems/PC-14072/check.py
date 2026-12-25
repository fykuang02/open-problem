"""Integer checks for the half power, including both arcs and the even antipode."""
import itertools, math, collections
def split(d):
    k=max(i for i in range(1,math.isqrt(d)+1) if d%(i*i)==0)
    return d//(k*k),k
for L,b in [(8,2),(9,2),(11,3),(12,3),(13,3),(14,4)]:
    M=L//2
    ds=[d for d in range(b,(L-b)//2+1) if split(d)==(d,1) and 4*d>M]
    roots=sorted({split(d)[0] for d in range(1,M+1)})
    scale=math.factorial(M)
    worst=0
    for delta in itertools.product((-1,0,1),repeat=b):
        if not any(delta): continue
        t=max(i for i,x in enumerate(delta) if x)
        coeff=[]
        for y in range(b,L):
            v=[0]*len(roots)
            for x,z in enumerate(delta):
                e,k=split(min(y-x,L-y+x))
                v[roots.index(e)]+=z*(scale//k)
            coeff.append(v)
        for k,d in enumerate(ds):
            piv=[coeff[a+t-b][roots.index(d)] for a in ds]
            assert piv[k]==delta[t]*scale and not any(piv[k+1:])
        law=collections.Counter(tuple(sum(sign*v for sign,v in zip(signs,col))
                                      for col in zip(*coeff))
                                for signs in itertools.product((-1,1),repeat=L-b))
        hits=sum(v*v for v in law.values())
        assert hits*2**len(ds)<=4**(L-b)
        worst=max(worst,hits)
    print("L b m worst_collision bound",L,b,len(ds),worst/4**(L-b),2.0**(-len(ds)))
print("Integer pivot and radical collision tests passed.")
