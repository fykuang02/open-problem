"""Upper spectral bound by a rational square factor plus an integer row-norm remainder."""
from star import *
from fractions import Fraction as F
import math
G=1<<37
V=1<<24
def upper_star(coeff,den):
    # x = linear combination of Hermitian parts of words. Rounding never enters a claim uncharged.
    err=0; M=np.zeros((1024,1024),np.int64); total=0
    for i in np.flatnonzero(coeff):
        n=int(coeff[i]); q=round(F(n*G,den))
        if q and (not lifts(cf.mons[i]) or 80%len(lifts(cf.mons[i]))): q=0
        if q:
            I,J,W=entries(cf.mons[i])
            total+=abs(q)
            assert total*160<2**62
            M[I,J]+=q*W
        err+=abs(n*G-q*den)
    assert np.array_equal(M,M.T)
    assert sum(np.count_nonzero(p) for p in matrices(M))==np.count_nonzero(M)
    d=G*160
    best=None
    for block in matrices(M):
        n=len(block)
        w,U=np.linalg.eigh(block.astype(float)/d)
        h=math.ceil((w[-1]+1e-8)*10**9)
        Y=np.rint(V*(U*np.sqrt((h/10**9-w).clip(min=0)))).astype(np.int64)
        assert int(np.max(abs(Y.astype(object))))**2*n<2**62
        # M/d + (Y/V)(Y/V)^T = h/10^9 I + E.  Take largest diagonal + row sum off-diagonal.
        # Exact, even if the candidate was inaccurate.
        D=math.lcm(d,V*V)
        S=block.astype(object)*(D//d)+(Y@Y.T).astype(object)*(D//(V*V))
        r=max(int(sum(abs(x) for x in row)+row[i]-abs(row[i])) for i,row in enumerate(S))
        best=r if best is None else max(r,best)
    return F(best,D)+F(err,G*den),F(err,G*den)

