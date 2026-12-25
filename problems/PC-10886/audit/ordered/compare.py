"""Compare the independent computation with rows.py, plus local algebra checks."""
import sys
from itertools import product, permutations
from pathlib import Path
import audit as a

if not __debug__:
    raise SystemExit("enable assertions")
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"certificate/upper"))
import rows

def local():
    # Matrix product with each vector indexed by spin at its own side.
    r,s=a.r,a.s
    M=a.np.array([[r,1],[1,r]],dtype=object)
    D=a.np.array([[1,0],[0,-1]],dtype=object)
    inv=D@M@D/(r**2-1)
    assert (M@inv==a.np.eye(2,dtype=int)).all()
    assert (M@D@inv@D@M==M*a.np.array([[a.c0-1,a.c0+1],[a.c0+1,a.c0-1]],dtype=object)).all()

    # Exhaust all possible neighbour counts on a t,u,v,w star. Existing
    # local consistency constraints can only shrink this set.
    def group(x,p,t): return tuple(h*x[k] for h,k in zip(t,p))
    stars={tuple(group(x,p,t) for x in ((2,1,0),(3,1,0),(4,1,0),(3,2,0)))
           for t in a.C for p in permutations(range(3))}
    assert len(stars)==24
    retained=set(a.C)|{x for star in stars for x in star}
    assert len(retained)==104
    for star in stars:
        for i,x in enumerate(star):
            assert {y for y in retained if a.adj(x,y)}==({star[1]} if i!=1 else set(star)-{x})
    assert all(not any(a.adj(x,y) for y in retained) for x in a.C)
    assert set().union(*({x for x in a.pts if a.adj(x,y) and a.dist(x)==3} for y in a.B))==(
        set(a.C)|{t for t,*_ in stars}|{x for x in a.pts if max(map(abs,x))==a.dist(x)==3})
    deg=[3,3,5,5]
    powers=[s**k for k in range(20)]
    low=1
    for m in product(*(range(k+1) for k in deg)):
        z=[0,0]
        for state in product([0,1],repeat=4):
            n=sum(k-j if i else j for k,j,i in zip(deg,m,state))
            n+=sum(state[i]!=state[1] for i in (0,2,3))
            z[state[0]]+=powers[n]
        low=min(low,min(z)/max(z))
    assert low>a.X
    h=(s*s+a.X)/(1+s*s*a.X)
    assert s*h*h>a.rho[0]>0 and h>a.rho[1]>0
    print("PASS transfer Gram matrix and 576 star environment counts")

def main():
    local()
    reps,own=a.orbits(a.B)
    rs,Z=a.exact_residual(reps)
    orig,rs0,err,Q,c=rows.make(a.r)
    assert a.np.array_equal(own,orig)
    d=max(abs(x-y) for x,y in zip(rs,rs0))
    print("Ceil(max residual deviation x 1e15) =",a.ceil(d*10**15))
    for t in (0,3,6):
        assert a.deleted(t)==rows.free(a.r,t)
    assert d<err
    print("PASS 3 deletion sums, all shell indices and residual errors")
if __name__=="__main__":
    main()
