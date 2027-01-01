"""Integer finite tests of the pseudospin rotation, bond masks, and weighted Fourier pairing.
Only the Python standard library is used. No imported certificate logic.
"""
from itertools import product
from collections import defaultdict

def require(flag,msg):
    if not flag:raise ArithmeticError(msg)

# Two sites in interleaved site-spin order, matrix units as dictionaries.
def word(seq):
    out={}
    for s in range(16):
        t=s
        amp=1
        for field in seq[::-1]:
            j=abs(field)-1
            if ((t>>j)&1)==int(field>0):break
            if (t&((1<<j)-1)).bit_count()%2:amp=-amp
            t ^= 1<<j
        else:out[t,s]=amp
    return out
def diag(vals):return {(i,i):v for i,v in enumerate(vals) if v}
def add(*args):
    out=defaultdict(int)
    for a,X in args:
        for pair,v in X.items():out[pair]+=a*v
    return {k:a for k,a in out.items() if a}
def mul(A,B):
    out=defaultdict(int)
    for (i,j),v in A.items():
        for (j1,k),w in B.items():
            if j==j1:out[i,k]+=v*w
    return {k:a for k,a in out.items() if a}
def comm(A,B):return add((1,mul(A,B)),(-1,mul(B,A)))
def conserve(A):return {(i,j):v for (i,j),v in A.items() if i.bit_count()==j.bit_count()}

def fock():
    left=add((1,word((1,2))),(-1,word((-2,-1))))
    right=add((-1,word((3,4))),(1,word((-4,-3))))
    kin=add(*[(-1,word((i,-j))) for i,j in ((1,3),(2,4),(3,1),(4,2))])
    n1=[(i&3).bit_count() for i in range(16)]
    n2=[(i>>2).bit_count() for i in range(16)]
    cnt=0
    for mu,r,s in product([-3,0,1,4,7],range(-2,3),range(-2,3)):
        onsite=diag([8*((p==2)+(q==2))-mu*(p+q) for p,q in zip(n1,n2)])
        K=add((r,left),(s,right))
        H=add((1,kin),(1,onsite))
        require(not conserve(comm(H,K)),'linear')
        # Compare the double commutator, four times the coefficient
        # of u^2/2 in exp(-uK/2) H exp(uK/2).
        angular=diag([-4*(4-mu)*((p-1)*r*r+(q-1)*s*s) for p,q in zip(n1,n2)])
        target=add((-(r-s)**2,kin),(1,angular))
        require(conserve(comm(comm(H,K),K))==target,'rotation')
        cnt+=1
    print('Pseudospin double commutator on the full two-site Fock space',cnt,'PASS')
    # X and its adjoint have the stated projections, including signs.
    mask=diag([int((v&10)==0) for v in range(16)])
    X=mul(mask,word((1,-3)))
    Y=mul(mask,word((3,-1)))
    require(mul(X,Y)=={(1,1):1} and mul(Y,X)=={(4,4):1},'conditional hop')
    cnt=0
    for i,j,R,S in product(range(4),range(4),range(4),range(4)):
        # Both spin and directed-bond averages kept as sums.
        d0=d1=0
        for m,n,f,g in [(i,j,R*R,S*S),(j,i,S*S,R*R)]:
            a,b=m&1,m>>1
            c,d=n&1,n>>1
            for u,v,x,y in [(a,b,c,d),(b,a,d,c)]:
                I=u*(1-v)*(1-x)*(1-y)
                D=u*v
                d0+=f*(I+D+u*(1-v)*y-2*D*y-u+v*y+D*x*y)
                d1+=f*(x*y*v-D*y)
        require(d0==d1,'mask expansion')
        require(d1==(R*R-S*S)*(int(j==3)*i.bit_count()-int(i==3)*j.bit_count()),'bond reversal')
        require(abs(d1)<=abs(R*R-S*S),'quarter after averages')
        cnt+=1
    print('Conditional hopping projections and spin-averaged triple-occupancy terms',cnt,'PASS')

# Inverse Fourier coefficients evaluated on every binary down-spin mask
# touched by the pair (origin, z), prior to any translational averaging.
O=(0,0)
D=[(0,1),(0,-1),(1,0),(-1,0)]
def plus(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[0],-a[1]
def masks(i,occ):
    return [1-occ[i],occ[i]]+[occ[plus(i,d)] for d in D]

def laurent(z):
    P=10**5
    l,b,h,r,s,t,w,f,g=-200494,153042,14208,48637,-96717,450,24349,27793,27544
    # Matrix scaled by 8P. Evaluate each entry for this displacement.
    zero=int(z==O)
    e=-2*int(z in D)
    A=[[0]*6 for _ in range(6)]
    A[0][0]=(8*P-w)*e-8*l*zero
    A[1][1]=(8*P+8*s+4*t)*e+8*(8*P+w-l)*zero
    A[0][1]=A[1][0]=(8*P+4*s)*e+8*b*zero
    for j,d in enumerate(D,2):
        for m,v in enumerate([r,s]):
            for p,ii,jj in ((z,m,j),(neg(z),j,m)):
                side=int(plus(p,neg(d)) in D and p not in (O,plus(d,d)))
                A[ii][jj]=(-8*h+(1-3*m)*w)*zero+8*v*(p==d)-4*f*(p==plus(d,d))-4*g*side
        for k,c in enumerate(D,2):
            if k==j:A[j][k]=16*h*zero
            elif c==neg(d):A[j][k]=8*t*(z==c)+8*f*(z==plus(c,c))
            else:A[j][k]=8*g*(z==plus(c,neg(d)))
    def expected(occ):
        u=occ[O]
        if z==O:
            return 8*((8*P+w)*u-l)+2*w*(1-3*u)*sum(occ[d] for d in D)
        if z in D:return -16*P+2*w*(1-u)*(1-occ[z])
        return 0
    return A,expected

def symbol():
    count=0
    for z in product(range(-2,3),repeat=2):
        ids=sorted({O,z,*D,*(plus(z,c) for c in D)})
        K,rhs=laurent(z)
        for bits in product((0,1),repeat=len(ids)):
            occ=dict(zip(ids,bits))
            L=masks(O,occ)
            R=masks(z,occ)
            x=sum(R[i]*K[i][j]*L[j] for i in range(6) for j in range(6))
            # Since equality is sitewise and displacementwise, it is
            # unaffected by a common factor sqrt(F_i F_{i+z}).
            require(x==rhs(occ),'binary Laurent coefficient')
            count+=1
    print('Displacement-resolved six-field identity for binary masks',count,'PASS')
if __name__=='__main__':
    fock()
    symbol()
