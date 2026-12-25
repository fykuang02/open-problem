"""Exact block and criterion tests, standard library only."""
from fractions import Fraction as Q
from itertools import product,combinations,permutations


def mat(n,f):
    return [[f(i,j) for j in range(n)] for i in range(n)]


def kron(a,b):
    m=len(b)
    return mat(m*len(a),lambda i,j:a[i//m][j//m]*b[i%m][j%m])


def mul(a,b):
    n=len(a)
    return mat(n,lambda i,j:sum(a[i][k]*b[k][j] for k in range(n)))


def lin(*terms):
    return mat(len(terms[0][1]),lambda i,j:sum(u*x[i][j] for u,x in terms))


def sub(a,ids):
    return [[a[i][j] for j in ids] for i in ids]


def det(a):
    n=len(a)
    z=Q()
    for key in permutations(range(n)):
        v=(-1)**sum(key[j]<key[i] for i in range(n) for j in range(i+1,n))
        for i,j in enumerate(key):
            v*=a[i][j]
        z+=v
    return z


def psd(a):
    return all(det(sub(a,ids))>=0 for m in range(1,len(a)+1)
               for ids in combinations(range(len(a)),m))


def verify(a,b,t,E,x):
    c=a+b
    d=c-2*t
    K=2*a*b+c*t
    H=-2*a*b+c*E+c*t+E*E+2*E*t+2*t*t
    L=t*(2*a+E+t)-x
    R=t*(b-a+E+t)+x
    y=c*t-x
    r=(H+(L*L-R*R)/K)/2
    u=(-2*a*b+3*a*E+4*a*t-b*E+E*E+2*E*t+2*t*t-2*x)/2-r
    ident=[[1,0],[0,1]]
    # binary order 00,01,10,11
    h=[[0]*4,[0,b,-t,0],[0,-t,a,0],[0,0,0,E]]
    Y=[[0]*4,[0,(a*b-t*t)/2+a*t-x,x-a*t,0],
       [0,x-a*t,(t*t-a*b)/2+a*t-x,0],[0,0,0,u]]
    h1,h2=kron(h,ident),kron(ident,h)
    # Original, unsymmetrized g_3 with corrected divergence.
    J=lin((1,Y),(Q(1,2),mul(h,h)),(-d/2,h))
    M=lin((1,mul(h1,h1)),(-d,h1),(1,mul(h1,h2)),(1,mul(h2,h1)),
          (1,kron(ident,J)),(-1,kron(J,ident)))
    P=sub(M,[4,2,1])
    B=sub(M,[6,5,3])
    assert P==[[x,-x-t*t,t*t],[-x-t*t,c*t+2*t*t,-y-t*t],[t*t,-y-t*t,y]]
    assert B==[[r,-L,t*t],[-L,K,-R],[t*t,-R,H-r]]
    assert M[7][7]==3*E*E-d*E and M[0][0]==0
    assert all(M[i][j]==0 for i,j in product(range(8),repeat=2)
               if bin(i).count('1')!=bin(j).count('1'))
    assert psd(P)==(x>=0 and y>=0 and x*y>=t**4)
    assert psd(B)==(K*(H+2*t*t)>=(L+R)**2 and K*(H-2*t*t)>=(L-R)**2)
    return psd(P) and psd(B) and M[7][7]>=0,K*(H+2*t*t)-(L+R)**2


for a in [Q(1),Q(3,2)]:
    ok,margin=verify(a,2-a,Q(1,4),Q(1,2),a/4)
    print('a =',a,'feasible at x=at?',ok,'plus margin',margin)
    assert ok==(a>1) and (margin>=0)==ok
count=0
for a,b,t,E in product(range(1,5),range(1,5),[Q(1,2),Q(1),Q(3,2)],[Q(1,3),Q(2)]):
    if a*b<=t*t:
        continue
    for j in range(-1,6):
        verify(Q(a),Q(b),t,E,j*(a+b)*t/4)
        count+=1
print(count,'rational block, principal-minor and Schur tests passed')
