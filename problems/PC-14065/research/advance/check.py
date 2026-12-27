"""Exact local projection tests and checks on the exponent algebra (Python 3)."""
from collections import defaultdict
from fractions import Fraction as F
from math import comb, sqrt
from pathlib import Path

def root(f, lo, hi):
    assert f(lo)*f(hi)<0
    for _ in range(60):
        mid=(lo+hi)/2
        if f(lo)*f(mid)<=0:
            hi=mid
        else:
            lo=mid
    return (lo+hi)/2

def exponents():
    h=root(lambda x:10*x**3-29*x**2+33*x-12,.65,.66)
    r=root(lambda x:x**4-7*x**3+x**2+23*x-12,.55,.56)
    b=(64-sqrt(352))/78
    assert abs(39*b*b-64*b+24)<1e-12
    print("width, height thresholds, conditional mass exponent:",
          *(f"{a:.12f}" for a in (h,r,b,2/b-1)))
    for theta in (F(0), F(1,2), F(2,3)):
        poly=lambda v:16*v*v+(8*theta-38)*v+18-5*theta
        for v in (F(0),F(1,2),F(2,3),F(1)):
            lam=6-8*v
            left=v-lam+(v-F(1,2))*lam
            right=v-lam/2+(v-1)*lam
            assert left==right and -2*left-theta*(lam-1)==poly(v)
        print("theta",theta,"smaller root",f"{root(poly,.6,.7):.12f}")
    assert poly(F(2,3))==poly(F(11,8))==0
    vpair=(71-sqrt(817))/64
    print("box-only pairing threshold",f"{vpair:.12f}")
    assert 0.66230 < vpair < 2/3 and abs(32*vpair**2-71*vpair+33)<1.e-12
    for v in (F(0),F(5,8),F(2,3)):
        lam=6-8*v
        assert 2*v-2*lam+(8*v/3-2)*lam+lam/3 == -2*(32*v*v-71*v+33)/3
    for m in range(1,11):
        for degree in range(m):
            assert sum((-1)**j*comb(m,j)*(4*j+1)**degree for j in range(m+1))==0
    print("spatial difference moments, orders 1..10: OK")

# Pauli coordinates 1,2,3 stand for X,Y,Z, with the two initial sites 0,1.
N=9
def word(*entries):
    w=[0]*(2*N+2)
    for x,a in entries:
        w[N+x]=a
    return tuple(w)

def apply_K(v):
    # K = i[H,.] is real skew. Our finite box contains the entire causal hull
    # for the commutator orders used here, without periodic boundary terms.
    out=defaultdict(F)
    for w,val in v.items():
        assert w[0]==w[-1]==0
        for i,(x,y) in enumerate(zip(w,w[1:])):
            if x==y:
                continue
            for a in (1,2,3):
                l=x not in (0,a)
                r=y not in (0,a)
                if l==r:
                    continue
                active=x if l else y
                sign=-1 if (active-a)%3==1 else 1
                dest=w[:i]+(x^a,y^a)+w[i+2:]
                out[dest]+=sign*val/2
    return out

def dot(a,b):
    if len(a)>len(b):
        a,b=b,a
    return sum((v*b.get(w,0) for w,v in a.items()), F(0))

def projections():
    data=(Path(__file__).resolve().parents[1]/"further"/"jacobi_output.txt").read_text(encoding="utf-8")
    coeff=[F(0)]+[F(row.split()[2])/F(row.split()[4])
                   for row in data.splitlines() if row.startswith("b^2 ")]
    basis=[{word((0,1),(1,2)):F(1),word((0,2),(1,1)):F(-1)}]
    norms=[dot(basis[0],basis[0])]
    assert norms[0]/16==F(1,8)
    b2=[F(0)]
    for k in range(8):
        v=apply_K(basis[k])
        if k:
            for w,val in basis[k-1].items():
                v[w]+=b2[k]*val
        v={w:c for w,c in v.items() if c}
        assert all(dot(v,u)==0 for u in basis)
        basis.append(v)
        norms.append(dot(v,v))
        b2.append(norms[-1]/norms[-2])
        assert b2[-1]==coeff[k+1]
    print("monic commutator coefficients, depths 1..8: OK")
    x,mass,w=F(0),F(1),F(1)
    for n in range(1,5):
        step={}
        charge={}
        for d in range(1,n+1):
            step[word((d,3))]=F(1,4)
            step[word((1-d,3))]=F(-1,4)
        for i in range(-n,n+1):
            for j in range(i+1,n+2):
                if max(j,1)-min(i,0)<=n+1:
                    charge[word((i,1),(j,2))]=F(1,4)
                    charge[word((i,2),(j,1))]=F(-1,4)
        assert 8*dot(step,step)==n
        assert 8*dot(charge,charge)==(n+1)*(3*n+2)//2
        x+=1/(w*b2[2*n-1])
        w*=b2[2*n-1]/b2[2*n]
        mass+=w
        for target,start,expected in ((step,1,x),(charge,0,mass)):
            value=8*sum(dot(target,basis[k])**2/norms[k]
                        for k in range(start,2*n+1,2))
            assert value==expected
        print("exact projections",n,"x =",x,"M =",mass)

if __name__=="__main__":
    exponents()
    projections()
