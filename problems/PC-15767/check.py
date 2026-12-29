"""Finite checks for the strict online model. Only exact rational arithmetic."""
from fractions import Fraction as Q
from math import comb,perm,prod
from functools import lru_cache

def feasible(rows,chosen,k):
    for root in range(len(rows)):
        b=1<<root
        if b&chosen:
            ball=b
            for _ in range(k):
                old=ball
                for i,row in enumerate(rows):
                    if old>>i&1: ball |= row
            if ball&chosen!=b:return False
    return True

def test(n,k,p,m):
    def extend(rows,mask):
        bit=1<<len(rows)
        return tuple(row|(bit if mask>>i&1 else 0) for i,row in enumerate(rows))+(mask,)
    @lru_cache(None)
    def dp(rows,chosen):
        if not feasible(rows,chosen,k):return Q(0)
        t=len(rows)
        if chosen.bit_count()+n-t<m:return Q(0)
        if t==n:return Q(1)
        val=Q(0)
        for mask in range(1<<t):
            a=mask.bit_count()
            new=extend(rows,mask)
            value=max(dp(new,chosen),dp(new,chosen|(1<<t)))
            val+=p**a*(1-p)**(t-a)*value
        return val
    value=dp((),0)
    def survival(s):
        if not s:return Q(1)
        return (1-p)**s+s*p*(1-p)**(s-1)
    upper=prod(survival(s) for s in range(m))
    # M=m without slack. For a rigorous finite lower bound require the
    # entire last window to be feasible (a stronger event).
    lower=prod((1-p**j)**(comb(m,2)*perm(n-2,j-1)) for j in range(1,k+1))
    assert lower<=value<=upper
    print('n,k,p,m',n,k,p,m,'optimal online',value,'upper',upper)
    dp.cache_clear()
for k in (2,3):
    for p in (Q(1,4),Q(1,2)):test(5,k,p,3)
# Check the triple count for one designated later internal vertex.
for m in range(3,51):
    assert sum((j-1)*(m-j) for j in range(2,m+1))==comb(m,3)
    assert sum(comb(j,2) for j in range(2,m))==comb(m,3)
print('PASS')
