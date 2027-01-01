"""Rational probability budgets and discrete geometry checks."""
from fractions import Fraction as Q
from math import factorial
def small(n):return Q(1,10**n)
# e>2.7 and e^(9/8)<10/3 by a series with a geometric tail.
e0=Q(27,10)
x=Q(9,8)
s=sum(x**k/factorial(k) for k in range(10))
assert s+x**10/factorial(10)/(1-x/11)<Q(10,3)
assert e0**230>10**96 and e0**150>4*10**60
assert e0**5>10**2 and e0**800000>10**1200
eps=small(63)
q=2*small(259)
ordinary=144*q*eps**-3
large=50*q*small(10000)*eps**-16/(1-8*small(8992))
assert ordinary+large<small(66)
assert eps+ordinary+large<small(62)
assert 4*small(600)*10**303/(1-2*small(398))<small(290)
assert small(100)+small(600)<small(96)
assert 8*small(62)<small(60)
print("small defect sum",float(ordinary),"large defect sum < 1e-9000")
assert large<small(9000)
# Center grid in one mesh cell. Squared distances to axis segments.
count=0
for i in range(1,32):
    for j in range(1,32):
        a=0 if i<=8 else 32 if i>=24 else None
        b=0 if j<=8 else 32 if j>=24 else None
        for h in range(-1,3):
            for g in range(-1,2):
                for u,v,U,V in [(g*32,h*32,(g+1)*32,h*32),(h*32,g*32,h*32,(g+1)*32)]:
                    if max(0,u-i,i-U)**2+max(0,v-j,j-V)**2>=64:continue
                    if a!=None and b!=None:
                        assert (a,b) in [(u,v),(U,V)]
                    elif a!=None:assert u==U==a and v==0
                    else:assert v==V==b and u==0
                    count+=1
print("nearby unit-edge intersections checked",count)
for k in range(1,40):
    box=range(-k,2+k)
    cut=sum((x+dx not in box or y+dy not in box) for x in box for y in box
            for dx,dy in [(1,0),(-1,0),(0,1),(0,-1)])
    assert cut==8*k+8<=16*k
print("square cuts tested",39)
