"""Checks for the three-site mark. Python 3, numpy, sympy."""
import numpy as np
import sympy as sp
from itertools import product
signs=list(product((-1,1),repeat=2))
def moment_formula():
    # Orthogonal projection onto polynomials of the three-level Hamiltonian.
    a,b=sp.symbols('a b',real=True)
    M=sp.Matrix([[a,1,0],[1,0,1],[0,1,b]]) # twice A shifted by two
    B=[sp.eye(3),M,M**2]
    G=sp.Matrix(3,3,lambda i,j:sp.trace(B[i]*B[j]))
    W=sp.Matrix(3,3,lambda i,j:B[j][i,i])
    V=W*G.inv()*W.T
    loss=[sp.factor(1-V[j,j]) for j in range(3)]
    center=[sp.cancel(sum(l.subs({a:1+s,b:1+t}) for s,t in signs)/4) for l in loss]
    assert all(p>sp.Rational(1,2) for p in center)
    print("Exact trimer losses at zero:",center)
    print("Decimals:",[float(p) for p in center])
    return sp.lambdify((a,b),loss,'numpy',cse=True)
form=moment_formula()
def mark(x,y):
    return sum(np.asarray(form(2*e*x+1+s,-2*e*y+1+t)) for s,t in signs for e in (-1,1))/8
def full(x,y):
    bits=np.array(list(product((0,1),repeat=3)))
    z=2*bits-1
    loss=np.zeros(3)
    for s,t in signs:
        H=np.diag(x*bits[:,0]-y*bits[:,2]+(s*z[:,0]+z[:,0]*z[:,1]+z[:,1]*z[:,2]+t*z[:,2])/4)
        for p,u in enumerate(bits):
            for i in (0,1):
                if u[i]!=u[i+1]:
                    v=u.copy()
                    v[i],v[i+1]=v[i+1],v[i]
                    H[p,int(v@[4,2,1])]=0.5
        for k in range(4):
            g=bits.sum(1)==k
            A=np.linalg.eigh(H[np.ix_(g,g)])[1]**2
            loss+=np.sum(1-(A.T@z[g])**2,axis=0)/32
    return loss
err=max(np.max(np.abs(full(x,y)-mark(x,y))) for x,y in [(0.,0.),(.3,.7),(-.1,.2),(-7.9,2.25),(1.,-1.)])
print("8-state versus moment projection max abs error:",err)
assert err<1e-11
# For max(|x|,|y|)>=10 one bare site is separated from both others
# by >=5, hence by >=4 after static shifts in either sector.
# ||offdiag||=sqrt(1/2). The commutator estimate gives total
# escape <= 2*(2 sqrt(1/2)/4)^2=1/4 for that site.
for n in [400,800,1600,3200]:
    q=(np.arange(n)+.5)*20/n-10
    thresholds=np.array([.30,.40,.45,.50])
    counts=np.zeros(thresholds.size)
    for j in range(0,n,32):
        low=np.min(mark(q[j:j+32,None],q[None,:]),axis=0)
        counts+=[(low>h).sum() for h in thresholds]
    print("midpoint grid",n,"lambda estimates at",thresholds,counts*(20/n)**2/4)
