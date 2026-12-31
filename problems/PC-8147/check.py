"""Compare formula (1)-(2) with pivot valuations of the signed matrix."""
from itertools import product
def mul(a,b):
    c=0
    while b:
        if b&1:c^=a
        b>>=1
        a<<=1
        if a>=64:a^=67  # X^6+X+1
    return c
assert all(len({mul(i,j) for j in range(64)})==64 for i in range(1,64))
def chi(n,x):
    a,b=0,1
    for _ in range(n):a,b=b,mul(b,x)^a
    return b
def A(n):
    r=[x for x in range(64) if not chi(n,x)]
    assert len(r)==n//2
    return r
def val(n):
    return (n&-n).bit_length()-1
def formula(l,m,h):
    t=val(h)
    out=[]
    for a,b in product(A(l),A(m)):
        if a==b:
            e=t+int(t>0 and a==1)
            out.extend([e,e+1])
        elif chi(h-1,mul(a^b,a^b))==0:
            e=t+2+int((mul(a,a)^mul(a,b)^mul(b,b))==0)
            out.extend([e,e])
    return sorted(x for x in out if x)
def direct(l,m,h):
    coords=list(product(range(l),range(m),range(2*h-1)))
    white=[x for x in coords if sum(x)%2==0]
    black={x:i for i,x in enumerate(x for x in coords if sum(x)%2)}
    mat=[]
    for x in white:
        row=[0]*len(black)
        for j,z in product(range(3),(-1,1)):
            y=list(x)
            y[j]+=z
            if tuple(y) in black:row[black[tuple(y)]]=(-1)**sum(x[:j])
        mat.append(row)
    mod=1<<16
    out=[]
    shift=0
    while mat:
        pair=next(((i,j) for i,r in enumerate(mat) for j,x in enumerate(r) if x%2),None)
        if pair is None:
            mod//=2
            assert mod>1
            shift+=1
            mat=[[x//2 for x in row] for row in mat]
            continue
        i,j=pair
        r=mat.pop(i)
        inv=pow(r.pop(j),-1,mod)
        for k,row in enumerate(mat):
            c=row.pop(j)*inv%mod
            if c:mat[k]=[(x-c*y)%mod for x,y in zip(row,r)]
        if shift:out.append(shift)
    return out
count=0
for l,m in [(2,2),(2,4),(4,4),(4,6),(6,6)]:
    for h in [1,2,3,4,5,6,7,8,9]:
        v=formula(l,m,h)
        assert direct(l,m,h)==v,(l,m,h,v)
        count+=1
        if h in (3,8):print((l,m,2*h-1),v)
print(count,"box profiles agree")
