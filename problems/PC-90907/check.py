"""Exact finite-grid tests with a telegraph nearest-neighbour coupling."""
import numpy as np
from scipy.integrate import quad

def data(coords,h,alpha,s):
    d=abs(coords[:,None]-coords[None,:])
    g=(1+d)**(-1-s)
    n=len(coords)
    X=1.-2*((np.arange(1<<n)[:,None]>>np.arange(n))&1)
    base=(np.log1p(np.exp(-2*h)*X[:,:-1]*X[:,1:])).sum(axis=1)-n*np.log(2)
    U=h*h*(X*(X@g)).sum(axis=1)
    w=np.exp(base+alpha*U)
    Z=w.sum()
    return np.log(Z),U@w/Z,(X.T*w)@X/Z,g

# Discrete halves share their central site so that all internal pairs match.
# Omit the duplicated self-energy of that single point.
for h,s,alpha in [(.17,.45,.34),(.25,1.,.18),(.36,.7,.74)]:
    R=3
    x=np.arange(-2*R,2*R+1)*h
    L,dL,C,g=data(x,h,alpha,s)
    l,dl,C0,_=data(x[:2*R+1],h,alpha,s)
    m=2*R
    dF=dL-2*dl+h*h
    cross=2*h*h*np.sum((C*g)[:m,m+1:])
    assert dF+1e-12>=cross
    # At a fixed distance j there are j-1 strictly straddling pairs.
    small=2*h*h*sum((j-1)*g[m,m+j]*C0[R,R+j] for j in range(1,R+1))
    assert cross+1e-12>=small
    lmargin=[]
    for j in list(range(R))+list(range(3*R+1,4*R+1)):
        rhs=0.
        for i in range(R,3*R+1):
            for k in list(range(R))+list(range(3*R+1,4*R+1)):
                K=2*alpha*h*h*g[i,k]+(np.arctanh(np.exp(-2*h)) if abs(k-i)==1 else 0.)
                rhs+=C0[R,i-R]*np.tanh(K)*C[k,j]
        lmargin.append(rhs-C[m,j])
    assert min(lmargin)>-1e-11
    z=1.e-5
    F=lambda a:data(x,h,a,s)[0]-2*data(x[:2*R+1],h,a,s)[0]+a*h*h
    assert abs((F(alpha+z)-F(alpha-z))/(2*z)-dF)<1e-8
    print("h s alpha derivative cross smaller-window min-Simon-margin",*(f"{v:.6g}" for v in [h,s,alpha,dF,cross,small,min(lmargin)]))
for s in (.3,.7,1.):
    for R in (2,32,512,8192):
        tail=lambda u:(1+u)**(-s)/s
        H=quad(tail,0,R)[0]
        expected=np.log1p(R) if s==1 else ((1+R)**(1-s)-1)/(s*(1-s))
        assert abs(H-expected)<1e-9*H
    print("Integrated tail at R=8192 for s",s,format(H,".5f"))

# Finite check of the weighted differential inequality. Truncate exterior
# edges only (they add the same linear weights to phi and to E).
from itertools import combinations

def verify_differential(d,u,alpha,field):
    pos=np.arange(-4,5)
    z=4
    r=np.exp(-u)
    a=alpha*np.exp(u)
    def weights(x,y):
        D=np.abs(x[:,None]-y[None,:])
        near=(D==1)
        added=2*a*d*d*(1+d*D)**(-1.55)*(D>0)
        J=near*np.arctanh(np.exp(-2*r*d))+added
        Jp=near*r*d/np.sinh(2*r*d)+added
        assert np.all(Jp>=np.tanh(J)/3)
        return J,Jp,np.tanh(J)
    J,Jp,w=weights(pos,pos)
    ext=np.r_[np.arange(-18,-4),np.arange(5,19)]
    outside=weights(pos,ext)[2].sum(axis=1)
    def law(S,h):
        n=len(S)
        X=1.-2*((np.arange(1<<n)[:,None]>>np.arange(n))&1)
        logs=.5*np.sum((X@J[np.ix_(S,S)])*X,axis=1)+d*h*X.sum(axis=1)
        p=np.exp(logs-logs.max())
        return X,p/p.sum()
    X,p=law(list(range(len(pos))),field)
    m=p@X
    cov=(p*(X[:,z]-m[z]))@X
    deriv=m[z]*np.sum(p*(X[:,z]-m[z])*np.sum((X@Jp)*X,axis=1))
    phis=[]
    for k in range(len(pos)):
        for sub in combinations([i for i in range(len(pos)) if i!=z],k):
            S=[z,*sub]
            Y,P=law(S,0.)
            corr=(P*Y[:,0])@Y
            phis.append(corr@(w[S].sum(axis=1)-w[np.ix_(S,S)].sum(axis=1)+outside[S]))
    assert len(phis)==256
    bound=(2/3)*(m[z]/m.max())*((1-m[z]**2)*min(phis)-outside@cov)
    assert deriv+1.e-10>=bound
    print('u, derivative, lower bound, min cut, exterior error',*(format(x,'.7f') for x in (u,deriv,bound,min(phis),outside@cov)))
    return bound

bounds=[verify_differential(.3,u,.3,2.) for u in [0.,.25,.5,1.]]
assert max(bounds)>0

# Check the two FK comparisons in Section 6 on the whole five-site graph.
from itertools import product
n=5
edges=list(combinations(range(n),2))
d=.25
g=lambda i,j:(1+d*abs(i-j))**(-1.4)
def matrices(b):
    J=np.array([(np.arctanh(np.exp(-2*d)) if j-i==1 else 0)+2*b*d*d*g(i,j) for i,j in edges])
    graph=[]
    masks=[]
    for mask in product(range(2),repeat=len(edges)):
        labels=list(range(n))
        for (i,j),on in zip(edges,mask):
            if on:
                left,right=labels[i],labels[j]
                labels=[right if x==left else x for x in labels]
        masks.append(mask)
        graph.append((2.**len(set(labels)), np.equal.outer(labels,labels)))
    masks=np.array(masks)
    weights=np.exp(masks@np.log(np.expm1(2*J)))*np.array([k for k,C in graph])
    P=weights/weights.sum()
    C=np.einsum('i,ijk->jk',P,np.array([c for k,c in graph]))
    np.testing.assert_allclose(C,data(np.arange(n)*d,d,b,.4)[2],atol=2e-14,rtol=0.)
    return J,P,masks,C
J,P,masks,C=matrices(.4)
JJ,PP,_,CC=matrices(.91)
for lo,hi in [(0,0),(0,1),(1,1)]:
    def closed(J,connected):
        return np.exp(-2*J) if connected else 2/(1+np.exp(2*J))
    assert np.all(closed(JJ,hi) <= closed(J,lo)*np.exp(J-JJ)+1.e-14)
# A union with independent edges can be computed by the subset CDF.
cdf=np.array([P[(masks<=s).all(axis=1)].sum()*np.exp((J-JJ)@(1-s)) for s in masks])
union=cdf.copy()
for bit in range(len(edges)):
    pick=masks[:,bit].astype(bool)
    union[pick]-=union[~pick]
assert union.min()>=-1.e-12 and abs(union.sum()-1)<1.e-12
# Re-evaluate connectivity by powers of the adjacency matrix.
adj=np.tile(np.eye(n,dtype=int),(len(masks),1,1))
for k,(i,j) in enumerate(edges):
    adj[:,i,j]=adj[:,j,i]=masks[:,k]
UC=np.einsum('i,ijk->jk',union,np.linalg.matrix_power(adj,n)>0)
assert np.all(C<=UC+1.e-12) and np.all(UC<=CC+1.e-12)
print("FK endpoint, initial / union with independent edges / final",*(format(x[0,-1],'.7f') for x in (C,UC,CC)))
