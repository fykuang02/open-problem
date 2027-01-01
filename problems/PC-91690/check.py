"""Low-order signed permutation checks for the half-space ASEP notes."""
from fractions import Fraction as F
from collections import Counter


def inverse(w):
    out = [0]*len(w)
    for i, value in enumerate(w,1):
        out[abs(value)-1] = i if value > 0 else -i
    return tuple(out)


def step(law, q, alpha):
    # Integer weights. Total attempted rate per bulk pair is 1+q.
    den = q.denominator * alpha.denominator
    new = Counter()
    for w,weight in law.items():
        a = int(den*alpha)
        new[(-w[0],)+w[1:] if w[0] > 0 else w] += a*weight
        for i in range(len(w)-1):
            r = den if w[i] < w[i+1] else int(den*q)
            new[w] += (int(den*(1+q))-r)*weight
            new[w[:i]+(w[i+1],w[i])+w[i+2:]] += r*weight
    assert sum(new.values()) == sum(law.values())*int(den*(alpha+(len(w)-1)*(1+q)))
    return new


def test(q, alpha):
    # Observations at most three bonds from the wall cannot reach the
    # far end through five Poisson attempts in this chain of length ten.
    law = Counter({tuple(range(1,11)):1})
    for steps in range(6):
        neg, pair, xpos, shifted, original = (Counter() for _ in range(5))
        for w,weight in law.items():
            x = inverse(w)
            assert law[x] == weight
            for j in range(1,7):
                neg[j] += weight*(w[j-1] < 0)
                pair[j] += weight*(max(w[j-1],w[j]) < 0)
                xpos[j] += weight*(x[0] >= j)
            for n in (2,3):
                for m in (2,3):
                    original[n,m,x[0] <= -n,x[1] <= -m] += weight
                    shifted[n,m,x[1] <= 1-n,x[2] <= 1-m] += weight
        assert original == shifted
        for n in (2,3,4):
            assert neg[n] == sum(k for w,k in law.items() if w[0] <= -n)
            assert pair[n] == sum(k for w,k in law.items() if max(w[0],w[1]) <= -n)
            assert alpha*xpos[n] == neg[n-1]-q*neg[n]-(1-q)*pair[n-1]
        if steps < 5:
            law = step(law,q,alpha)
    g = 1-q
    r = min(F(1,2),alpha/g)
    d = g*(1-2*r)
    atom = 1-r-g*r*(1-r)/alpha
    assert (g-d)/(2*g)+(g*g-d*d)/(4*g*alpha)+atom == 1
    assert (atom > 0) == (2*alpha > g)
    # Integrate Martin's diagonal and both triangles on the top r-square.
    tie = g*(r*r/2-r**3/3)
    assert tie+(1+q)*r*r/2+g*r**3/3 == r*r
    print("q, alpha, states, gap, atom, tie",q,alpha,len(law),d,atom,tie)


for rate in (F(1,5),F(2,3)):
    for source in ((1-rate)/4,(1-rate)/2,F(1)):
        test(rate,source)
