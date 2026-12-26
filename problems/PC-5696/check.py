"""Independent rational calculations in a two-replica observation model."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from math import pi,sin,lgamma,exp,log

def spin(flipped):
    return tuple(-1 if i in flipped else 1 for i in range(1,9))
def center(K):
    m=len(K)
    r=[sum(row)/m for row in K]
    return [[v-r[i]-r[j]+sum(r)/m for j,v in enumerate(row)] for i,row in enumerate(K)]
def stats(forms):
    S=[spin(())]*5+[spin(form) for form in forms]
    m,n=len(S),len(S[0])
    K=[[F(sum(x*y for x,y in zip(v,w)),n) for w in S] for v in S]
    R=center(K)
    C=center([[max(z,0) for z in row] for row in K])
    def sq(A):
        return F(n,m*m)*sum(v*v for rr in A for v in rr)
    diag=F(0)
    total=F(0)
    for i,j in product(range(n),repeat=2):
        c=F(sum(s[i]*s[j] for s in S),m)-F(sum(s[i] for s in S)*sum(s[j] for s in S),m*m)
        total+=c*c/n
        if i==j:
            diag+=c*c/n
    assert sq(R)==total
    # Compute directly by all ordered replica quadruples.
    def estimate(A):
        return F(n,m**4)*sum(A[i][j]*(A[i][j]-2*A[i][k]+A[k][l]) for i,j,k,l in product(range(m),repeat=4))
    assert estimate(K)==total and estimate([[max(z,0) for z in row] for row in K])==sq(C)
    delta=total-sq(C)
    # iid disorder permutation of the sites leaves equal nonzero modes.
    mode=diag-(total-diag)/(n-1)
    return Counter(q for row in K for q in row),total,diag,mode,delta
A=stats([(2,3,4),(5,7),(1,2,4,5),(2,)])
B=stats([(3,8),(3,4,6),(5,),(1,3,5,8)])
assert A[:-1]==B[:-1] and A[-1]>0>B[-1]
print("P(q) counts /81",[(str(k),v) for k,v in sorted(A[0].items())])
print("G0, mean diagonal and G(k!=0)",*(str(x) for x in A[1:-1]))
print("clipped losses",str(A[-1]),str(B[-1]))
# Stationary independent spins at beta=0 with the actual volumes.
for dim,sizes in [(5,range(6,11)),(6,range(5,9))]:
    for L in sizes:
        N=L**dim
        t=N//2
        u=exp(lgamma(2*t+1)-2*lgamma(t+1)-2*t*log(2))
        delta=.5+N*u*u/4
        print("beta=0 d=%d L=%d loss=%9.7f"%(dim,L,delta))
# Direct enumeration including odd N for the beta=0 formula.
for N in range(2,12):
    from math import comb
    assert sum(abs(sum(x)) for x in product([-1,1],repeat=N))==N*comb(2*(N//2),N//2)*2**(N%2)
# Published temperatures and stress tests with independent +/- two quoted errors.
print("D6 L  center(Txi-TR)  box minimum  box maximum")
for L,a,da,b,db in [(5,2.892,.006,2.680,.014),(6,2.809,.016,2.739,.015),(7,2.69,.04,2.74,.02)]:
    print(L,*(f"{a-b+s*(da+db):+.3f}" for s in [0,-2,2]))
print("D5 sizes  min(T0-TR) in box")
zero={6:(2.4765,.0008),7:(2.4529,.0009),8:(2.432,.012),9:(2.414,.017),10:(2.398,.012)}
for i,j,t,dt in [(6,7,2.20,.03),(7,8,2.23,.03),(8,9,2.30,.04),(9,10,2.30,.03),
                 (6,8,2.207,.006),(7,9,2.271,.006),(8,10,2.300,.005)]:
    gap=min(zero[L][0]-2*zero[L][1] for L in (i,j))-t-2*dt
    print(i,j,f"{gap:+.4f}")
