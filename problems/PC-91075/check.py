"""Finite checks using exact interval integrations of exponential terms."""
from fractions import Fraction as F
from itertools import permutations
import mpmath as mp

mp.mp.dps=56
E=mp.exp
def alt(sign):
    return -1 if sign%2 else 1
def vand(y):
    return mp.fprod(abs(v-u) for i,u in enumerate(y) for v in y[i+1:])
def perms(m):
    for p in permutations(range(m)):
        yield p,alt(sum(p[j]<p[i] for i in range(m) for j in range(i+1,m)))
def det(b,t):
    return mp.det(mp.matrix([[E(-a*x) for x in t] for a in b]))
def minor_I(b,t):
    return abs(det(b,t))/(vand(b)*vand(t))

# Check the unsymmetrized order and every X correction in (7)
# directly on a Hermitian matrix, before taking expectations.
M=mp.matrix([[3,2,-1],[2,-4,1],[-1,1,1]])
X=mp.diag([-2,-1,3])
m=M.rows
def word(s):
    V=mp.eye(m)
    for op in s:
        V=V*(X if op=='X' else M)
    return V
def trace(A):
    return sum(A[i,i] for i in range(m))
def diff_word(s,dM):
    return sum((word(s[:k])*dM*word(s[k+1:])
                for k,a in enumerate(s) if a=='M'),mp.zeros(m))
distinguishes=False
words=['M','MM','MXM','MMXM','MXMM','MXMXM']
for s in words:
    V=word(s)
    for i in range(m):
        x=X[i,i]
        drift=lhs=0
        for j in range(m):
            Eji=mp.zeros(m)
            Eji[j,i]=1
            dM=Eji*M-M*Eji
            lhs+=diff_word(s,dM)[j,i]
            drift+=(X[j,j]-x)*M[i,j]*V[j,i]
            assert trace(X*diff_word('MM',dM))==(X[j,j]-x)*(M*M)[i,j]
        assert drift==(M*X*V-x*M*V)[i,i]
        distinguishes |= bool(drift!=(V*X*M-x*V*M)[i,i])
        rhs=m*V[i,i]-trace(V)
        for k,a in enumerate(s):
            if a=='X':
                A=word(s[:k])
                B=word(s[k+1:])
                rhs+=(trace(X*A)-x*trace(A))*B[i,i]
        assert lhs==rhs
assert distinguishes
print("Ward identity component and order checks passed for",len(words),"words")

for n,guess in [(2,[.3,2]),(3,[.2,1,4]),(4,[.15,.9,2,5])]:
    rate=[1+j*mp.mpf('.1') for j in range(n)]
    def values(*t):
        return [alt(n)+2*sum(alt(n-1-i)*E(-b*x)
                             for i,x in enumerate(t)) for b in rate]
    t=list(mp.findroot(values,guess))
    assert 0<t[0] and all(u<v for u,v in zip(t,t[1:]))
    assert max(map(abs,values(*t)))<mp.mpf('1e-42')
    G=mp.matrix([[E(-b*x) for x in t] for b in rate])
    inv=G**-1

    def J(s,scale=1):
        # Integrate the augmented determinant against the sign on each
        # interval. A repeated final rate uses a differentiated last row.
        b=rate+[s]
        dup=s in rate
        nodes=[v*scale for v in t]
        polys=[]
        for j in range(n+1):
            cofactor=mp.matrix([
                [(-v if dup and i==n else 1)*E(-b[i]*v) for v in nodes]
                for i in range(n+1) if i!=j])
            polys.append(alt(j+n)*mp.det(cofactor))

        def tail(x):
            return sum(polys[j]*E(-a*x)/a*
                       (-(x+1/a) if dup and j==n else 1)
                       for j,a in enumerate(b))
        integral=alt(n)*tail(0)+2*sum(alt(n-i-1)*tail(x)
                                        for i,x in enumerate(nodes))
        extra=mp.fprod(abs(s-v) for v in rate if s!=v)
        return abs(integral)/(vand(rate)*extra*vand(nodes))

    D=[]
    ratios=[]
    for j,a in enumerate(rate):
        hp=-2*sum(alt(n-1-i)*x*E(-a*x) for i,x in enumerate(t))/a
        deriv=[alt(n-1-i)*inv[i,j]*hp/2 for i in range(n)]
        assert max(deriv)<0
        D.append(-deriv[-1])
        ratios.append(D[-1]/(minor_I(rate[:j]+rate[j+1:],t[:-1])*J(a)))
    assert abs(sum(a*d for a,d in zip(rate,D))-t[-1])<mp.mpf('1e-39')
    assert max(ratios)/min(ratios)-1<mp.mpf('1e-38')
    # Scaling J by dilating its switch nodes and replacing u by scale*u
    # gives the derivative N+1-EQ. Test stationarity relative to I_N.
    s=mp.mpf('1.05')
    def norm_ratio(r):
        return J(s,r)/minor_I(rate,[r*x for x in t])
    residual=mp.diff(norm_ratio,mp.mpf(1))
    assert abs(residual)<mp.mpf('1e-37')
    print("N",n,"T",mp.nstr(t[-1],12),"negative derivatives",n*n,
          "cofactor and dilation tests passed")

for e in (F(2,5),F(9,20),F(1,2)):
    powers=[1-3*e,2-5*e,F(1,2)-2*e]
    assert max(powers)<=0
    assert (max(powers)==0)==(e==F(2,5))
    print("packet exponent",e,"largest error exponent",max(powers))
