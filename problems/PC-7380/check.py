"""Exhaust the null/arrow replacement identity for local stack prefixes."""
from itertools import product
from fractions import Fraction as Q
from math import comb
def add(x,n):
 return x if not n else abs(x)+n
def use(x,c):
 assert x>=1
 if c=='s' and x==1:return -1
 return x-(c in ('l','r'))
count=0
for n,m,k in product(range(1,7),range(-1,8),range(9)):
 for c in 'slr0':
  assert use(add(n,k),c)==add(use(n,c),k)
  assert add(add(m,1),k)==add(m,k+1)
 assert (use(n,'0'),add(m,1))==(use(add(n,1),'r'),add(m,1))
 count+=1
print('legal addition and switch checks',count)
for c in (Q(1,7),Q(1,4),Q(3,8)):
 for M in (1,3,10,30):
  tv=sum(comb(M,k)*c**k*(1-c)**(M-k)*abs(k/(M*c)-1)for k in range(M+1))/2
  assert tv**2<=(1-c)/(4*M*c)
 print('c',str(c),'M=30 TV %.7f'%float(tv))
# Algebraic condition for finding 2w holes away from the prescribed sites
for q in (Q(1,7),Q(1,5),Q(2,3)):
 for w in range(1,9):
  n=(6*w*q.denominator+q.numerator-1)//q.numerator
  assert (q*n-3*w)/n>=q/2
print('all 24 reservoir thresholds passed')
