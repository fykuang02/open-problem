"""Small tests of spectral and geometric arguments, not the asymptotic proof."""
import numpy as np
from scipy.special import logsumexp
from math import log, cosh, tanh
def rank(A):
    rows={}
    for x in A:
        while x:
            i=x.bit_length()
            if i in rows:
                x ^= rows[i]
            else:
                rows[i]=x
                break
    return len(rows)

for L in (5,8,13):
    for offsets in [[(0,0),(0,1)],[(0,0),(0,1),(1,0)],
                    [(-1,0),(0,1),(1,0),(0,-1)]]:
        v=[sum(1<<((x+i)*L+y+j) for i,j in offsets)
           for x in range(1,L-1) for y in range(1,L-1)]
        assert rank(v)==(L-2)**2
    print("independent interior translates",L,len(v))
X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([1.,-1.])
def tensor(lst):
    t=np.eye(1)
    for a in lst:
        t=np.kron(t,a)
    return t
n=8
I=np.eye(2)
def word(p):
    return tensor([p.get(i,I) for i in range(n)])
H=sum(-word({i:Z,(i+1)%n:Z})+.7*word({i:X}) for i in range(n))
eig=np.linalg.eigvalsh(H)
v=.15
trial=(np.eye(2**n)+v*word({0:Z,1:Z}))@(np.eye(2**n)+v*word({4:Z,5:Z}))/2**n
assert abs(np.sum(trial*H.T)+2*v)<1.e-12
for t in (.35,1.,2.):
    assert logsumexp(-t*eig)>=n*log(2)+2*(t*v-v*v)
    # group the disjoint even and odd bonds and all singletons
    assert logsumexp(-t*eig)-n*log(2)<=n*9*t*t/2
print("noncommuting trial pressure and trace bounds OK")

# Exact product spectrum and a small final eigenvalue. Test the two
# distinct probability orderings used in the relative entropy argument.
n=10
p=.19
b=np.array([p**j.bit_count()*(1-p)**(n-j.bit_count()) for j in range(2**n)])
u=.5/n**3
A=np.sort(np.repeat(b/2,2))[::-1]
B=np.sort(np.r_[u*b,(1-u)*b])[::-1]
D=A@np.log(A/B)
x,y=-np.log(A)/n,-np.log(B)/n
assert abs(A@x+b@np.log(b)/n-log(2)/n)<1.e-12
assert n*(A@abs(x-y))<=D+np.linalg.norm(A-B,1)+1.e-12
assert abs(D+n*A@(x-y))<1.e-12
print("sorted spectral shift and log-ratio bound OK")
