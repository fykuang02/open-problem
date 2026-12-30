"""Exact light-cone probability for GKL by reduced ordered binary decision diagrams."""
from functools import lru_cache
from fractions import Fraction
import math
nodes=[(10**6,0,0),(10**6,1,1)]
ids={}
def node(v,l,h):
    if l==h:return l
    key=(v,l,h)
    if key not in ids: ids[key]=len(nodes);nodes.append(key)
    return ids[key]

@lru_cache(None)
def ite(a,b,c):
    if a==1:return b
    if a==0:return c
    if b==c:return b
    if b==1 and c==0:return a
    j=min(nodes[k][0] for k in (a,b,c))
    w=[nodes[k][1:] if nodes[k][0]==j else (k,k) for k in (a,b,c)]
    return node(j,*(ite(*z) for z in zip(*w)))

@lru_cache(None)
def event(t,x):
    if t==0:return node(x,0,1)
    s=t-1
    return ite(event(s,x),ite(event(s,x+1),1,event(s,x+3)),ite(event(s,x-1),event(s,x-3),0))

def probability(root,p):
    @lru_cache(None)
    def rec(x):
        if x<=1:return x
        _,lo,hi=nodes[x]
        return (1-p)*rec(lo)+p*rec(hi)
    return rec(root)
@lru_cache(None)
def weight(x):
    if x<=1:return 10**6*(1-x)
    _,lo,hi=nodes[x]
    return min(weight(lo),1+weight(hi))

if __name__=='__main__':
    from itertools import product
    for t in (1,2):
        root=event(t,0)
        for bits in product((0,1), repeat=6*t+1):
            state=list(bits)
            for _ in range(t):
                state=[int(state[j]+state[j+d]+state[j+3*d]>=2)
                       for j in range(3,len(state)-3)
                       for d in (1 if state[j] else -1,)]
            v=root
            while v>1:
                i,a,b=nodes[v]
                v=(a,b)[bits[i+3*t]]
            assert state==[v]
    root=event(8,0)
    q=probability(root,Fraction(1,8))
    assert weight(root)==6
    assert q<Fraction(207,10**6)
    ratio=Fraction(48,49)**6*Fraction(43*8,49*7)**43
    assert ratio<Fraction(101,100)
    assert 4312*q*ratio<Fraction(91,100)
    print('Direct GKL comparison passed at t=1 and 2.')
    print('Minimum Hamming weight:',weight(root))
    print('q_8(1/8) =',q)
    print('4312 times uniform upper bound < 91/100')
