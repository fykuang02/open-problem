import numpy as np
for L in (4,6,8,12):
    # A Z row, with f/g belonging to X checks. Same count after swapping colors.
    # Index a pair by plaquette and which horizontal side.
    for color in (0,1):
        terms=[]
        pairs={}
        for x in range(L):
            y=(color-x)%2
            v=("f" if y==0 else "g",x,y)
            a=x
            b=(x+1)%L
            pairs[x]=v
            terms += [(v,a),(v,b),(a,b)]
        seen=set()
        errors=[]
        for i in range(L):
            ops=[i]
            if i>0: ops.append(pairs[i-1])
            if i==L-1: ops.append(pairs[i])
            for q in ops:
                seen.add(q)
                errors.append(sum((a in seen)^(b in seen) for a,b in terms))
        assert not errors[-1] and max(errors)<=6
    print("L",L,"steps",len(errors),"max changed",max(errors))
X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([1.,-1.])
I=np.eye(2)
n=5
def local(A,j):
    return np.kron(np.eye(2**j),np.kron(A,np.eye(2**(n-1-j))))
A=[local(Z,j) for j in range(n)]
H=sum((1+.07*j)*local(X,j)@local(X,j+1) for j in range(n-1))+.42*sum(A)
S=np.linalg.multi_dot(A)
B=local(X,1)
assert np.linalg.norm(S@H-H@S)<1e-12 and np.linalg.norm(S@B+B@S)<1e-12
E,V=np.linalg.eigh(H)
A=[V.T@a@V for a in A]
q=(V.T@B@V)[0]
# Construct one odd energy matrix unit using opposite symmetry signs.
par=np.diag(V.T@S@V)
assert np.min(abs(par))>.99999
j=np.argmax(abs(q))
assert par[0]*par[j]<0
B=np.outer(np.eye(len(E))[0],np.eye(len(E))[j])
def P(x,w):
    return np.diag((abs(E-x)<=w).astype(float))
def product(p):
    t=p
    for a in A: t=p@a@t
    return t
for w in (1.,2.,3.,5.,10.):
    p,r=P(E[j],w),P(E[0],w)
    z=np.linalg.norm(P(E[0],1e-8)@(B@product(p)-product(r)@B)@P(E[j],1e-8))
    y=sum(np.linalg.norm(r@(B@a-a@B)@p) for a in A)
    assert z<=y+1e-10
    print("width",w,"compressed %.6f sum %.6f"%(z,y))
assert abs(z-2)<1e-10
