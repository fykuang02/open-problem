"""Finite arithmetic checks for the two-cut argument."""
from itertools import product
from fractions import Fraction
count=0
for cap,k in product(range(4),range(3)):
    length=2*cap+2*k+1
    capacity=length+2*k
    assert 2*length-capacity==2*cap+1
    for v,r,w,s in product(range(10),repeat=4):
        if v>cap and v>=r: continue
        if w>cap and w>=s: continue
        assert v-r+w-s<=2*cap
        assert 2*length+r+s-v-w>capacity
        count+=1
print("admissible boundary quadruples",count)
for length in (1,2,5,9):
    p=Fraction(3,5)
    prob=Fraction()
    for bits in product((0,1),repeat=length+1):
        loads=[a+b for a,b in zip(bits,bits[1:])]
        if sum(loads)==2*length:
            prob+=p**sum(bits)*(1-p)**(length+1-sum(bits))
    assert prob==p**(length+1)
    print("overlapping Bernoulli block",length,"all twos probability",prob)
