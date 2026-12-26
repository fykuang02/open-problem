"""Check both orderings with a complex covariance and independent boundary variables."""
from math import factorial, sqrt, exp, lgamma, log
import numpy as np
from scipy.linalg import expm, norm

gam=np.array([.51+1.32j,.51-1.32j])
d=np.array([1.7,.21])
e=d[::-1]
c=1j*np.sqrt((d+e)/2)
cp,cpp=-d/c,e/c
cov=lambda s:d@np.exp(-gam*s) if s>=0 else np.conj(d@np.exp(gam*s))
times=[0.,.33,.61,1.81]
C=np.array([[cov(s-r) for r in times] for s in times])
assert np.min(np.linalg.eigvalsh(C))>0
v=np.linalg.cholesky(C)
fields=[]
for row in v:
    op=np.zeros((5,5),complex)
    op[0,1:]=row
    op[1:,0]=row.conj()
    fields.append(op)
q=np.array([[.7,.31-.22j],[.31+.22j,-.6]])
H=np.array([[.52,1j],[-1j,.32]])
X=np.array([[.4+.6j,.9],[.22j,-.1]])
Y=np.array([[.02,.33j],[.2,.74]])
Z=np.array([[.7,.4],[.9j,.33]])
vacuum=np.diag([1.,0.,0.,0.,0.])
def Q(t):
    U=expm(1j*H*t)
    return U@q@U.conj().T

def bracket(a,x):
    return a@x-x@a
err=0.
for i,s in enumerate(times):
    for k,r in enumerate(times[:i]):
        initial=np.kron(X,vacuum)
        earlier=-1j*bracket(np.kron(Q(r),fields[k]),initial)
        mid=np.kron(Y,np.eye(5))@earlier@np.kron(Z,np.eye(5))
        final=-1j*bracket(np.kron(Q(s),fields[i]),mid)
        direct=np.trace(final.reshape(2,5,2,5),axis1=1,axis2=3)
        paired=sum(c[j]*np.exp(-gam[j]*(s-r))*bracket(Q(s),
              Y@(cp[j]*Q(r)@X+cpp[j]*X@Q(r))@Z) for j in range(2))
        err=max(err,norm(paired-direct))
assert err<1.e-12
print('six ordered complex bath pairs with an intermediate system map agree')

# For diagonal couplings, one coherence reduces to a sum of scalar driven oscillators.
z=np.array([.4+.32j,-.3+.21j])
u=np.array([-.21j,.22-.45j])
a,b=.7,-.6
A=(a-b)*c
B=cp*a+cpp*b
def coh(x,M):
    return np.array([x**n/sqrt(factorial(n)) for n in range(M)])
def closed(t):
    g=np.exp(-gam*t)
    L=(1-g)/gam
    return np.exp(np.sum(z*u*g+(A*u+B*z)*L+A*B*(t-L)/gam))
def finite(t,M):
    down=np.diag(np.sqrt(np.arange(1,M)),1)
    value=1.
    for j in (0,1):
        gen=A[j]*down+B[j]*down.T-gam[j]*np.diag(np.arange(M))
        value*=coh(z[j],M)@expm(t*gen)@coh(u[j],M)
    return value

for t in (.03,.6,2.3,8.):
    ref=closed(t)
    assert abs(finite(t,35)-ref)<2.e-12
    print('t',t,'real and imaginary parts',round(ref.real,8),round(ref.imag,8))
    g=np.exp(-gam*t)
    assert abs(ref/np.exp(np.sum(z*u*g)))<=exp(np.sum((abs(A*u)+abs(B*z))/gam.real))+1.e-12

r=.71
def weight(n):
    return exp(.5*(lgamma(n+1)+n*(1+log(r)-log(n)))) if n else 1.
assert max(weight(n+1)/weight(n) for n in range(80,1000))<.85
head=sum(weight(n) for n in range(80))
assert sum(weight(n) for n in range(80,1000))<=weight(80)/.15
print('one-variable coefficient sum through degree 79',round(head,7))

# Section 5. Independently integrate the Volterra products by a block exponential.
# Full and retained total-degree cutoffs have different dimensions.
def hierarchy(depth):
    labels=[(i,n-i) for n in range(depth+1) for i in range(n+1)]
    size=4*len(labels)
    L=np.zeros((size,size),complex)
    I=np.eye(2)
    def left(a):return np.kron(a,I)
    def right(a):return np.kron(I,a.T)
    for i,n in enumerate(labels):
        row=slice(4*i,4*i+4)
        L[row,row]=-1j*(left(H)-right(H))-(gam@np.array(n))*np.eye(4)
        for k in (0,1):
            for step in (-1,1):
                w=list(n)
                w[k]+=step
                if tuple(w) not in labels:continue
                j=labels.index(tuple(w))
                col=slice(4*j,4*j+4)
                if step==1:
                    L[row,col]=sqrt(w[k])*c[k]*(left(q)-right(q))
                else:
                    L[row,col]=sqrt(n[k])*(cp[k]*left(q)+cpp[k]*right(q))
    return L
L=hierarchy(5)
cut=hierarchy(2)
n=len(cut)
V=np.eye(len(L))[:,:n]
cross=V.T@L-cut@V.T
assert norm(cross[:12])<1.e-13 and norm(cross[:,n+16:])<1.e-13
G=np.block([[cut,cross],[np.zeros((len(L),n)),L]])
for time in (.1,.75,2.1):
    free=expm(time*cut)
    a=V.T@expm(time*L)@V
    correction=expm(time*G)[:n,n:]@V
    assert norm(a-free-correction)<1.e-11
    assert norm(a-free)>1.e-4
    strengths=[norm(expm(time*hierarchy(k))[:4,:4]-a[:4,:4]) for k in (2,3,4)]
    print('hard cut time',time,'physical errors',*(format(s,'.4g') if s>1.e-12 else '<1e-12' for s in strengths))

# One physical real exponential, a coherence with a unit coupling difference.
target=np.exp(-1)/2
for m in (20,60,180):
    def edge(depth):
        D=np.diag(np.sqrt(np.arange(1,depth+1)),1)
        return expm((-np.diag(np.arange(depth+1))+1j*(D+D.T))/m)[m,m].real
    diff=m*(edge(m)-edge(m+12))
    assert abs(diff-target)<1/m
    print('boundary m',m,'scaled error',round(diff,7),'limit',round(target,7))

# Section 6. Compare the two realizations at fixed depth, then check secular shifts.
from scipy.linalg import eigvals
from scipy.sparse import csr_matrix, bmat, eye as speye
from scipy.sparse.linalg import spsolve
G2=np.array([[4j,sqrt(2)],[-sqrt(2),3+4j]])
assert np.min(np.linalg.eigvalsh(((1-1j)*G2+(1+1j)*G2.conj().T)/2))>=3
rates=np.array([1+4j,2+4j])
residues=-rates**2*np.array([2.,-1.])
coeff=1j*np.sqrt(abs(residues)/2)
for m in (4,8,16,32,48):
    states=[(n-i,i) for n in range(m+1) for i in range(n+1)]
    pos={state:i for i,state in enumerate(states)}
    dim=len(pos)
    I=speye(dim,format='csr',dtype=complex)
    def a2(k):
        entries=[]
        for j,p in enumerate(states):
            if p[k]:
                x=list(p)
                x[k]-=1
                entries.append((pos[tuple(x)],j,sqrt(p[k])))
        i,j,v=zip(*entries)
        return csr_matrix((v,(i,j)),shape=(dim,dim))
    a0,a1=a2(0),a2(1)
    W=[a0-I,a1]
    M=sum(G2[i,j]*(W[i].T@W[j]) for i in range(2) for j in range(2))
    if m<=8:
        L=sum(-rates[k]*(a.T@a)+coeff[k]*a-(residues[k]/coeff[k])*a.T
              for k,a in enumerate([a0,a1]))
        assert abs(expm(.65*L.toarray())[0,0]-expm(.65*(4j*I-M).toarray())[0,0])<1.e-12
    v=np.array([1/sqrt(factorial(i)) if j==0 else 0. for i,j in states])
    v/=norm(v)
    edge=pos[(m,0)]
    l=np.zeros(dim,complex)
    b=np.zeros(dim,complex)
    l[edge]=b[edge]=4j
    # M v and v* M, divided by the last coherent coefficient.
    assert norm(M@v-b*v[edge])<1.e-13 and norm(M.T@v-l*v[edge])<1.e-13
    u=csr_matrix(v[:,None])
    scale=v[edge]**2
    d=4j*scale
    for step in range(12):
        mat=bmat([[M-d*I,u],[u.T,None]],format='csc')
        x=spsolve(mat,np.r_[b,0.])[:-1]
        dn=(4j-l@x)*scale
        if abs(dn-d)<scale*1.e-13:break
        d=dn
    assert abs(dn-d)<scale*1.e-10
    if m<=8:
        ev=eigvals(M.toarray())
        assert abs(ev[np.argmin(abs(ev))]-dn)<2.e-12
    drift=-dn*(exp(1)*factorial(m))
    assert abs(drift+4j)<6/m and drift.real<1.e-8
    print('coherence m',m,'scaled pole shift',format(drift.real,'.3g'),format(drift.imag,'.4f'))
