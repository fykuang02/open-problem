"""Exact Bernstein certificate. Standard Python 3.10+, no solver."""
from fractions import Fraction as F
from math import factorial, comb, lcm
a,b=F(78102,100000),F(79789,100000)
T0=F(157079632679489661923,10**20)
T1=T0+F(1,10**20)
def atan_pair(h):
    s=sum(F((-1)**j,(2*j+1)*h**(2*j+1)) for j in range(20))
    return s,s+F(1,41*h**41)
l,u=atan_pair(5)
v,w=atan_pair(239)
assert T0<8*l-2*w<8*u-2*v<T1
d0=F(196870124321,10**11)
d1=d0+F(1,10**11)
assert d0**2<T0**3<T1**3<d1**2
assert a*a<F(61,100) and b*b*T0>1
G=[[T] for T in (T0,T1)]
for vals in G:
    s=(1+vals[0])/2
    for j in range(1,6):
        s=(2*(2*j-1)*s-1)/(2*j+2)
        vals.append(2*s-F(1,j+1))
        assert vals[j]>0
def p(k,j):
    return F(factorial(k)*2**j,factorial(k-j)*factorial(2*j))
def moment(k,i):
    T=(T1,T0)[i]
    m=1+2*sum(p(k,j)*a**(2*j) for j in range(1,k+1))
    return sum(p(k,j)*G[i][j]/T**(j+1) for j in range(k+1))-m/(k+1)
def split(row):
    # Both halves have their coefficients multiplied by 2**degree.
    left=[];right=[]
    while row:
        k=len(row)-1
        left.append(row[0]<<k)
        right.append(row[-1]<<k)
        row=[i+j for i,j in zip(row,row[1:])]
    return left,right[::-1]
def parts(mat,r):
    if r==0:
        yield mat
    else:
        for m in zip(*(split(row) for row in mat)):
            yield from parts(m,r-1)
def solve(sign,nums):
    g={i+1:F(t,10**8) for i,t in enumerate(nums)}
    constant=sum(c*moment(k,int(c>0)) for k,c in g.items())
    # Residual power coefficients in ((x-a)/(b-a),z)
    m,n=9,12
    P=[[F(0)]*(n+1) for _ in range(m+1)]
    P[0][0]=F(2*sign,3)
    P[0][3]=-P[0][0]
    for k,c in g.items():
        for j in range(1,k+1):
            r=2*j-1
            for i in range(r+1):
                w=c*4*j*p(k,j)*comb(r,i)*a**(r-i)*(b-a)**i/(k+1)
                P[i][0]-=w
                P[i][2*k+2]+=w
    def bern(row,d):
        return [sum(row[j]*F(comb(i,j),comb(d,j)) for j in range(i+1)) for i in range(d+1)]
    mat=[bern(row,m) for row in zip(*(bern(row,n) for row in P))]
    den=lcm(*(q.denominator for row in mat for q in row))
    mat=[[int(q*den) for q in row] for row in mat]
    h,r=5,7
    val=0
    for M in parts(mat,h):
        # Integrate x via its positive Bernstein basis after maximizing z.
        bounds=[0]*(m+1) # residual vanishes at z=1
        for sub in parts(list(zip(*M)),r):
            for j,row in enumerate(sub):
                bounds[j]=max(bounds[j],max(row))
        val+=sum(bounds)
    err=(b-a)*val/(den*(m+1)*2**(h*m+n*r+h))
    U=sign*2*a/3+constant+err
    return 4*sign*U*(d1 if sign==1 else d0)-F(8,3)
lo=solve(-1,[-116677531,133462174,-125892697,66389549,-14594967])
hi=solve(1,[121009892,-131989620,114725386,-55265870,10993968])
print("outward bounds in millionths",lo*10**6//1,-((-hi)*10**6//1))
assert F(144865,100000)<lo<hi<F(144880,100000)
