"""Exact finite controls, using random labels and within-cell position marks."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product, permutations
from math import comb

N=3
J=4
cells=range(J)
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def dif(x,y):
    return tuple(a-b for a,b in zip(x,y))
def av(z):
    s=sum(z.values())
    return tuple(F(sum(x[i]*v for x,v in z.items()),s) for i in cells)
def counts(x):
    return tuple(x.count(i) for i in cells)

def run(single,marks):
    w={}
    for t in product(range(marks*J),repeat=N):
        x=tuple(a//marks for a in t)
        if single and len(set(x))<N: continue
        if marks==1:
            val=1+(sum(t)+min(t)+max(t))%13
        else:
            val=1+(3*t[0]*t[1]+t[2]**2+t[0])%11
        w[t]=val
    tot=sum(w.values())
    a=F(sum(v*sum(n*(n-1) for n in counts(tuple(i//marks for i in t))) for t,v in w.items()),
        tot*N*(N-1))
    q,G,U,R=[],[],[],[]
    for k in range(N):
        M=N-k
        q0,r0,g0,u0=0,0,0,0
        mass=0
        for p in permutations(range(N),k):
            groups=defaultdict(dict)
            for t,v in w.items():
                groups[tuple(t[i] for i in p)][t]=v
            for group in groups.values():
                size=sum(group.values())
                prob=F(size,tot*comb(N,k))
                if k>1:
                    prob/=2  # k at most two, ordered pin records
                mass+=prob
                z=defaultdict(int)
                fine=defaultdict(lambda:defaultdict(int))
                for t,v in group.items():
                    x=counts(tuple(t[i]//marks for i in range(N) if i not in p))
                    z[x]+=v
                    for i in range(N):
                        if i not in p: fine[i,t[i]][x]+=v
                m=av(z)
                qd=dot(m,m)/M
                q0+=prob*qd
                T=[[F(sum(v*x[i]*x[j] for x,v in z.items()),size)-m[i]*m[j]
                    for i in cells] for j in cells]
                Rcond=sum(dot(row,row) for row in T)/M
                r0+=prob*Rcond
                g0+=prob*sum(dot(row,row)/mu for row,mu in zip(T,m) if mu)/M
                for (lab,pos),zz in fine.items():
                    j=pos//marks
                    coarse=tuple(b+c/m[j] for b,c in zip(m,T[j]))
                    delta=dif(av(zz),coarse)
                    u0+=prob*F(sum(zz.values()),M*size)*dot(delta,delta)
                # Independent copy moments, integrating out copies 3 and 4.
                two=F(sum(v*u*dot(x,y)**2 for x,v in z.items() for y,u in z.items()),(size*M)**2)
                three=sum(v*dot(x,m)**2 for x,v in z.items())/(size*M**2)
                assert Rcond==M*(two-2*three+qd**2)
                assert M*(two-qd**2)==Rcond+2*sum(m[i]*dot(row,m) for i,row in enumerate(T))/M
        assert mass==1
        q.append(q0)
        R.append(r0)
        G.append(g0)
        U.append(u0)
    q.append(F(0))
    for k in range(N):
        M=N-k
        assert (M-1)*q[k+1]-M*q[k]+1+2*(M-1)*a==G[k]+U[k]
        assert R[k]<=(1 if single else M)*G[k]
    assert (sum(U)==0)==(marks==1)
    for c in (F(1,6),F(1,2),F(4,5)):
        def mean(y):
            n=len(y)-1
            return sum(comb(n,i)*c**i*(1-c)**(n-i)*z for i,z in enumerate(y))
        var=mean([x*x for x in q])-mean(q)**2
        val=0
        diff=q
        for r in range(1,N+1):
            diff=[b-a for a,b in zip(diff,diff[1:])]
            # Taylor coefficient = binom(N,r) times the binomial mean of order-r differences
            val+=comb(N,r)*(c*(1-c))**r*mean(diff)**2
        assert val==var
    print("single occupancy",single,"marks",marks,"states",len(w),
          "pair probability",a,"sum U",round(float(sum(U)),8))
for single in (True,False):
    for marks in (1,2): run(single,marks)
print("Exact one-pin and replica identities plus Bernoulli variance expansions passed")
