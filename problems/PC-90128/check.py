"""Check the spatial recurrence and weighted square on small matrices."""
import numpy as np

L=2
d=2**(4*L)
K=np.zeros((d,d))
I=np.arange(d)
def site(x,y):
    return 2*(x+L-1)+y
def flip(i,j,a):
    sel=I[(((I>>i)^(I>>j))&1)==1]
    K[sel^((1<<i)|(1<<j)),sel]+=a
for x in range(1-L,L+1):
    flip(site(x,0),site(x,1),3)
    if x<L:
        for y in range(2):
            flip(site(x,y),site(x+1,y),1)
def lower(v,x,y):
    i=site(x,y)
    b=np.zeros_like(v)
    sel=I[((I>>i)&1)==1]
    b[sel^(1<<i)]=v[sel]
    return b
rng=np.random.default_rng(487)
v=rng.normal(size=d)
for x in [0,1]:
    for y in [0,1]:
        b=lower(v,x,y)
        c=K@b-lower(K@v,x,y)
        a=lower(v,x-1,y)+lower(v,x+1,y)+3*lower(v,x,1-y)
        n=(I>>site(x,y))&1
        assert np.linalg.norm(c-(2*n-1)*a)<1e-10
        assert np.linalg.norm(n*(K@b))<=5*np.linalg.norm(b)+1e-10
print("Ladder signs and local error bound passed.")
M=32.
for R in [2,6,20]:
    # Interior support x=0,...,R with one extra row on both sides.
    a=np.array([M/np.sqrt(2)]+[M*np.sqrt(x+1) for x in range(R+1)])
    P=np.diag(a,-1)+np.diag(1/a,1)
    S=(P.T+P)/2
    B=(P-P.T)/2
    C=(S@B-B@S)[1:-1,1:-1]
    assert np.allclose(C.diagonal(),np.diff(a*a-a**(-2))/2)
    assert np.allclose(C.diagonal(2),-np.sinh(np.diff(np.log(a)))[1:-1])
    low=np.linalg.eigvalsh(C)[0]
    print("endpoint",R,"commutator minimum %.7f"%low)
    assert low>=M*M/4-1

for R in [5,20,70]:
    j=np.arange(R+1)
    theta=rng.random(R+1)**8
    # Continue theta by zero after R.
    sigma=2.**(-j)+(2.**(-abs(j[:,None]-j[None,:])))@theta
    a=np.sqrt(np.r_[16.,16.+1024.*np.cumsum(sigma)])
    P=np.diag(a,-1)+np.diag(1./a,1)
    S=(P.T+P)/2
    B=(P-P.T)/2
    C=(S@B-B@S)[1:-1,1:-1]
    assert np.linalg.eigvalsh(C-384*np.diag(sigma))[0]>=-1e-9
    assert np.all(a[1:]**2<=4112*(1+np.cumsum(theta)))
print("Variable-weight commutators and clustering constants passed.")
