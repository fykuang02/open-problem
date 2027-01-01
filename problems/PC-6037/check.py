from itertools import product
from math import comb,log
from fractions import Fraction as F
import numpy as np

# v upper threshold in units of .001, ten-thousandths for the eleven corrections
data={
    8:(2383,[9326,-664,-9088,3530,-4393,-4790,-3627,1037,-2464,-1882,568]),
    12:(3228,[5034,1338,-4365,1822,-1102,-10717,-7974,415,-432,303,175])
}
S=40000

def bit(m,i):
    return (m>>i)&1
def hop(m,i,j):
    if bit(m,i)==bit(m,j):return None
    mask=(1<<i)-(1<<(j+1)) # i>j
    return m^(1<<i)^(1<<j),(-1)**((m&mask).bit_count())

def matrix(u,nup,ndn):
    v,z=data[u]
    v*=S//1000
    b,c,s,d,e,p,q,r,h,f,g=[v0*(S//20000) for v0 in z]
    basis=list(product(*[[x for x in range(64) if x.bit_count()==n] for n in (nup,ndn)]))
    loc={state:k for k,state in enumerate(basis)}
    A=np.zeros((len(basis),len(basis)),dtype=np.int64)
    for row,state in enumerate(basis):
        oc=[sum(bit(a,i) for a in state) for i in range(6)]
        for i in range(6):
            x,y=divmod(i,3)
            mult=2 if y==1 else 1
            k=2 if y==1 else -1 # twice the site correction coefficient
            A[row,row]+=mult*(4*v*oc[i]-S*u//2*(oc[i]==1))//8
            A[row,row]+=k*(b*oc[i]+c*(oc[i]==1))
            for j in range(i):
                x0,y0=divmod(j,3)
                dx,dy=abs(x0-x),abs(y0-y)
                if max(dx,dy)>1:continue
                if dx*dy:
                    tau=S//8
                else:
                    w=2 if dy==0 and y==1 else 1 # four times bond weight
                    l=0 if dy else (2 if y==1 else -1)
                    a=2 if dy else (-4 if y==1 else -2)
                    A[row,row]+=(-v*w//4+s*l+d*a)*oc[i]*oc[j]
                    if oc[i]==oc[j]==1:
                        A[row,row]+=p*l+q*a
                        perm=f*l+g*a
                        if bit(state[0],i)==bit(state[0],j):
                            A[row,row]+=perm
                        else:
                            u1,s1=hop(state[0],i,j)
                            u2,s2=hop(state[1],i,j)
                            A[row,loc[(u1,u2)]]-=s1*s2*perm
                    tau=-S*w//4+e*l+r*a+h*l*(oc[i]+oc[j]-2)
                for spin in (0,1):
                    z0=hop(state[spin],i,j)
                    if z0 is not None:
                        m,sign=z0
                        out=list(state)
                        out[spin]=m
                        A[row,loc[tuple(out)]]+=tau*sign
    assert np.array_equal(A,A.T)
    return A

def positive(A):
    # Require A/S >= 1/10000 I. The second 1/10000 covers the rounding residual.
    scale=10**7
    margin=scale**2//10000
    eye=np.eye(len(A),dtype=np.int64)
    L=np.linalg.cholesky(A/S-2.e-4*eye)
    assert np.all(np.isfinite(L)) and np.max(np.abs(L))<10
    Q=np.rint(scale*L).astype(np.int64)
    # Bound all integer products, partial sums, subtractions and row sums.
    amax=int(np.abs(A).max())*(scale**2//S)+2*margin
    qmax=int(np.abs(Q).max())**2*len(Q)
    assert amax+qmax<2**63
    R=A*(scale**2//S)-2*margin*eye-Q@Q.T
    assert int(np.abs(R).max())*len(Q)<2**63
    assert int(np.abs(R).sum(axis=1).max())<margin

for u in data:
    total=0
    for nup,ndn in product(range(7),repeat=2):
        A=matrix(u,nup,ndn)
        if nup+ndn in (0,12):
            assert A.size==1 and A[0,0]==0
        else:
            positive(A)
            total+=len(A)
    assert total==4094
    print("U",u,"at",F(data[u][0],1000),"strict directions",total,"gap at least",F(1,10000))

# Half-filled Neel Slater trial at U=12. Alternating binomial bounds.
def partial(k,j):
    return sum((F((-1)**i*comb(2*i,i)*comb(2*(i+j),i+j)**2,
                  4**i*7**(2*i)) for i in range(k+1)),F())
m=partial(15,0)
g0=partial(15,1)/56
g1=partial(16,1)/56
assert 0<m<1 and 0<g0<g1
v=F(31298,10000)
margin=8*g0+3*(1+m*m)-v*(2+4*g1*g1)
assert margin>F(1,100000)
print("U=12, Neel lower witness at",v,"positive difference >",F(1,100000))

# Relative wave profile for one up and one down hole, U=8.
# Integers chosen via log are proposed coefficients only.
R=112
def pair(x,y):
    k=x*x+y*y
    if k>=R*R:return 0
    if k==0:return 5423
    def phi(r):return log(R*R/r)*(1-r/(R*R))**2*(1+.35/(r+1))
    return round(10000*phi(k)/phi(1))
p={(x,y):pair(x,y) for x in range(-R,R+1) for y in range(-R,R+1)}
norm=sum(a*a for a in p.values())
v=F(225015,100000)
energy=(8*v-8)*norm+8*p[0,0]**2-4*v*p[1,0]**2
hopping=0
for (x,y),a in p.items():
    for (i,j),t in [((1,0),4),((0,1),4),((1,1),1),((1,-1),1)]:
        hopping+=t*a*p.get((x+i,y+j),0)
assert energy<hopping
assert norm==43210616321 and energy-hopping==-F(6159726037,2500)
print("U=8, two holes at",v,"energy numerator",energy-hopping,"norm",norm)
print("Neel lower margin",float(margin))
