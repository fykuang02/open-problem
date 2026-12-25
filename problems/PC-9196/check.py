"""Exact blockade-window certificate, no external packages."""
from itertools import product
from fractions import Fraction as Q
from pathlib import Path

def words(w):
    return [v for v in product((0,1),repeat=w)
            if all(a+b<=1 for a,b in zip(v,v[1:]))]

W=words(10)
X=words(8)
idx={v:i for i,v in enumerate(W)}
ix={v:i for i,v in enumerate(X)}
d=len(W)
A=[[0]*len(X) for _ in X]
F=[[0]*len(X) for _ in X]
N=1_000_000
for line in Path(__file__).with_name('certificate.txt').read_text(encoding='ascii').splitlines():
    c,i,j,z=line.split()
    i,j,z=int(i),int(j),int(z)
    assert c in ('F','T') and 0<=i<=j<len(X)
    if c=='T':
        assert sum(X[i]+X[j])%2==0
        A[i][j]=A[j][i]=z
    else:
        assert X[i][0]==X[j][0] and X[i][-1]==X[j][-1]
        assert sum(X[i]+X[j])%2==1
        F[i][j],F[j][i]=z,-z

def entry(Z,a,b,start):
    if a[:start]!=b[:start] or a[start+8:]!=b[start+8:]:
        return 0
    return Z[ix[a[start:start+8]]][ix[b[start:start+8]]]

def rowH(a):
    # 16 times the Hamiltonian with field lambda = +1/32.
    h={idx[a]:sum(a[1::2])-sum(a[::2])}
    for r in range(1,9):
        if a[r-1]+a[r+1]==0:
            h[idx[a[:r]+(1-a[r],)+a[r+1:]]]=16
    return h

H=[rowH(v) for v in W]
G=[[entry(F,a,b,1) for b in W] for a in W]
B=[]
for i,a in enumerate(W):
    row=[]
    for j,b in enumerate(W):
        u=entry(A,a,b,0)-entry(A,a,b,2)
        # 16 N (I/4 - M - A_left + A_right - [H,F]).
        x=16*((N//4-N*(a[0]-a[1]))*(i==j)-u)
        x-=sum(h*G[k][j] for k,h in H[i].items())
        x+=sum(h*G[i][k] for k,h in H[j].items())
        row.append(x)
    B.append(row)
assert all(B[i][j]==B[j][i] for i in range(d) for j in range(i))

# Fraction-free positive-definiteness test by Sylvester's criterion.
# Successive pivots are the leading principal minors.
prev=1
for k in range(d):
    pivot=B[k][k]
    assert pivot>0, (k,pivot)
    for i in range(k+1,d):
        for j in range(i,d):
            num=pivot*B[i][j]-B[k][i]*B[k][j]
            B[i][j],remainder=divmod(num,prev)
            assert remainder==0
    prev=pivot
f=Q(max(sum(map(abs,row)) for row in F),N)
print('Interior and full dimensions:',len(X),d)
print('All',d,'leading principal minors are positive.')
print('Field endpoints are related by excitation parity.')
print('Upper bound on norm of F:',f)
print('Endpoint correction in the integral:',2*f)
# Independent finite-ring operator checks of the acceleration identity
# and the two supporting lines for the staggered pair density.
for L in (6,8,10,12):
    ring=[w for w in words(L) if w[0]+w[-1]<=1]
    q={w:sum(w[::2])-sum(w[1::2]) for w in ring}
    q2={w:sum((-1)**i*w[i]*w[(i+2)%L] for i in range(L)) for w in ring}
    links={w:[w[:i]+(1-w[i],)+w[i+1:] for i in range(L)
               if w[i-1]+w[(i+1)%L]==0] for w in ring}
    for w in ring:
        row={z:0 for z in ring}
        for y in links[w]:
            assert (q[w]-q[y])**2==1
            for z in links[y]:
                row[z]+=q[w]-2*q[y]+q[z]
        assert row[w]==2*q2[w] and all(v==0 for z,v in row.items() if z!=w)
        assert abs(q2[w]-2*q[w])<=L//2
        assert abs(3*q2[w]-2*q[w])<=L//2
    print('Exact commutator and pair inequalities passed at L =',L)
print('PASS')
