"""Exact IDLA exit recurrence and one-defect absorbing-walk checks."""
from fractions import Fraction as F
from math import comb, factorial, sqrt, exp, pi


def first_hit(length):
    # Compute the probability of absorption at length from each starting
    # position by eliminating the tridiagonal Laplace equations.
    if length == 1:
        return [F(0),F(1)]
    diag = [F(2)]*(length-1)
    rhs = [F(0)]*(length-1)
    rhs[-1] = F(1)
    for i in range(1,length-1):
        diag[i] -= 1/diag[i-1]
        rhs[i] += rhs[i-1]/diag[i-1]
    for i in range(length-2,-1,-1):
        rhs[i] = (rhs[i]+(rhs[i+1] if i+1<len(rhs) else 0))/diag[i]
    return [F(0)]+rhs+[F(1)]


hits = [None]+[first_hit(i) for i in range(1,66)]
law = [F(1)]
for k in range(2,65):
    new = [F(0)]*k
    for l,mass in enumerate(law):
        right = hits[k][l+1]
        new[l] += right*mass
        new[l+1] += (1-right)*mass
    law = new
    assert sum(law)==1 and law==law[::-1]
    for j in range(k):
        volume = F(sum((-1)**i*comb(k+1,i)*(j+1-i)**k
                       for i in range(j+2)),factorial(k))
        assert law[j] == volume
    assert sum(q*(j-F(k-1,2))**2 for j,q in enumerate(law)) == F(k+1,12)
    span2,shift2 = F(0), F(0)
    for j in range(1,k+1):
        block = set(range(1,k+1))-{j}
        for x,prob in [(0,1-hits[j][j-1]),(k+1,hits[k+1-j][1])]:
            hull = block | {x}
            lo,hi = min(hull),max(hull)
            span2 += prob*(hi-lo-k+1)**2/2
            shift2 += prob*F(hi+lo-k-1,2)**2/2
    H = sum(F(1,j) for j in range(1,k))
    assert span2==H and shift2==H/4+F(1,k)
    if k in (2,4,8,16,32,64):
        err = max(abs(sqrt(k)*float(w)-sqrt(6/pi)*exp(-6*(j-(k-1)/2)**2/k))
                  for j,w in enumerate(law))
        print(f"k={k:2d} scaled point-mass error {err:.7f} "
              f"span second moment slope {float(span2):.8f} "
              f"shift variance slope {float(shift2):.8f}")
print("All exact tests passed, k=2 through 64")
