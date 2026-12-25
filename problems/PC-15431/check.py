"""Two Trotter steps, with integer weights. No floating-point subtraction."""

def mm(A,B):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]

def traceprod(A,B):
    return sum(x*y for r,c in zip(A,zip(*B)) for x,y in zip(r,c))

d=16
# One-site transfer [[3,1],[1,3]] on four independent sites.
Q=[[3**(4-(i^j).bit_count()) for j in range(d)] for i in range(d)]
# A = X on site 0, B = Z on site 3.
A=[[int(i==j^1) for j in range(d)] for i in range(d)]
B=[[(1-2*(i>>3))*int(i==j) for j in range(d)] for i in range(d)]
bonds=[(0,1),(1,2),(0,2),(1,2,3)]
def factor(i,e):
    parity=sum((i>>j)&1 for j in bonds[e])%2
    return 1+int(parity==(e==2))
def connected(mask):
    seen={0}
    for _ in range(4):
        for e,z in enumerate(bonds):
            if mask>>e&1 and seen.intersection(z):seen.update(z)
    return 3 in seen
def digits(mask):
    return [e for e in range(len(bonds)) if mask>>e&1]
full=(1<<len(bonds))-1
num=[]
den=[]
for mask in range(full+1):
    D=[1]*d
    for e in digits(mask):
        D=[v*factor(i,e) for i,v in enumerate(D)]
    T=[[q*D[j] for j,q in enumerate(row)] for row in Q]
    W=mm(T,T)
    Z=sum(W[i][i] for i in range(d))
    den.append(Z*Z)
    num.append(traceprod(mm(A,B),W)*Z-traceprod(A,W)*traceprod(B,W))
def expand(values,mask):
    return sum((-1)**((mask^k).bit_count())*values[k] for k in range(full+1) if (k&mask)==k)
s=0
for mask in range(full+1):
    x=expand(num,mask)
    y=expand(den,mask)
    assert y>=0
    if not connected(mask):
        assert x==0
    else:
        s+=x
assert num[-1]==s!=0
print("masks",full+1,"disconnected",sum(not connected(k) for k in range(full+1)))
print("connected numerator",s,"denominator",den[-1])
print("all disconnected coefficients vanish")
