"""Six labels, two hidden sheets. Check rates exactly and short blocks numerically."""
from collections import defaultdict
from fractions import Fraction as F
from math import log, isclose

def graph(t):
    w = {}
    for i in range(6):
        for s in [0, 1]:
            p, q = (F(5,2), F(3,2)) if not s else (F(3,2), F(5,2))
            h = t if not s else 1
            w[i,s] = {((i+1)%6,s):p, ((i-1)%6,s):q,
                      ((i+2)%6,s):h, ((i-2)%6,s):h, ((i+3)%6,1-s):4}
    return w

def scores(t):
    w = graph(t)
    R = {x:sum(row.values()) for x,row in w.items()}
    assert all(len({a for a,b in row})==len(row) for row in w.values())
    assert all(R[x]==sum(row.get(x,0) for row in w.values()) for x in w)
    for bit in (0,1):
        alt = lambda x:(x[0], x[1]^bit)
        total = 0
        for x,row in w.items():
            for y,rate in row.items():
                total += rate*log((rate/R[x])/(w[alt(y)][alt(x)]/R[alt(x)]))/12
        target = log(5/3) if not bit else (t-1)*log(5*t/(4+t))
        assert isclose(total,target,abs_tol=1e-12)
    Z = sum(R.values())
    paths = {((x[0],),x):R[x]/Z for x in w}
    values=[]
    for n in range(1,7):
        paths = {(v+(y[0],),y):a*rate/R[x] for (v,x),a in paths.items()
                 for y,rate in w[x].items()}
        words = defaultdict(F)
        for (v,x),a in paths.items():
            words[v]+=a
        assert sum(words.values())==1
        kl = sum(float(a)*log(a/words[v[::-1]]) for v,a in words.items())
        if t==1:
            assert all(a==words[v[::-1]] for v,a in words.items())
        values.append(float(Z/12)*kl/n)
    print("t =",t," trace-clock rD/n =",["%.6f"%v for v in values])

for t in (1,2,3):
    scores(t)
print("Unscaled microscopic rate %.9f, physical time after insertion %.9f" %
      (log(5/3),12/16*log(5/3)))
