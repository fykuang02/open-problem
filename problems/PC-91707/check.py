"""Finite consistency checks for PC-91707, standard library."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from math import comb, log, log1p, pi, cosh, fsum


def q(t):
    return F(comb(2*t, t), 2*4**t) if t else F(1)


def accounting(w):
    # Propagate coefficients backwards, adding independent bond variances.
    x = Counter()
    var = F()
    for a in reversed(w):
        x[0] += a
        for parity in (1, 0):
            y = Counter()
            for i in {j-(j-parity)%2 for j in x}:
                u,v = x[i],x[i+1]
                y[i] = y[i+1] = F(u+v,2)
                var += F((u-v)**2, 2)
            x=y
    var += sum(v*v for v in x.values())
    assert var==sum(a*b*q(abs(i-j)) for i,a in enumerate(w) for j,b in enumerate(w))
    return x[0]


def distribution(n):
    # State is the labels of the observation ancestors, propagated
    # backwards. Equal positions share the same earlier swap coin.
    states = Counter({(0,): F(1)})
    for _ in range(1,n):
        for parity in (1,0):
            new=Counter()
            for xs,p in states.items():
                bonds=tuple(x-(x-parity)%2 for x in xs)
                keys=sorted(set(bonds))
                for swaps in product((0,1),repeat=len(keys)):
                    c=dict(zip(keys,swaps))
                    new[tuple(2*b+1-x if c[b] else x for x,b in zip(xs,bonds))]+=p/2**len(keys)
            states=new
        states=Counter({(0,)+xs:p for xs,p in states.items()})
    records=Counter()
    for xs,p in states.items():
        keys=sorted(set(xs))
        for bits in product((0,1),repeat=len(keys)):
            c=dict(zip(keys,bits))
            records[tuple(c[x] for x in xs)]+=p/2**len(keys)
    assert sum(records.values())==1
    return records


def marginal(d,f):
    a=Counter()
    for xs,p in d.items():
        a[f(xs)]+=p
    return a


def cmi(d):
    left=marginal(d,lambda x:x[:-1])
    right=marginal(d,lambda x:x[1:])
    mid=marginal(d,lambda x:x[1:-1])
    return fsum(p*log(p*mid[x[1:-1]]/(left[x[:-1]]*right[x[1:]])) for x,p in d.items())


def run():
    for n in range(1,42):
        assert accounting([0]*(n-1)+[1])==q(n)
        accounting([i*i%7-3 for i in range(n)])
    print('exact backward return and variance checks through 41 steps')
    d=distribution(6)
    for i in range(1,6):
        assert sum(p*(2*x[0]-1)*(2*x[i]-1) for x,p in d.items())==q(i)
    both=marginal(d,lambda x:x[:3])
    assert both==marginal(d,lambda x:x[3:])
    e=fsum(p*log(p/(both[x[:3]]*both[x[3:]])) for x,p in d.items())
    tri=sum(min(t,6-t)*cmi(marginal(d,lambda x:x[:t+1])) for t in range(1,6))
    assert abs(e-tri)<2e-14
    print('six-bit words',len(d),'adjacent-block MI %.12f triangular sum %.12f'%(e,tri))
    h=0.001
    integ=-h*fsum(log1p(-0.5/cosh(pi*h*i)**2) for i in range(-10000,10001))/(4*pi)
    assert abs(integ-1/32)<1e-12
    print('spectral integral %.12f'%integ)


if __name__=='__main__':
    run()
