from fractions import Fraction as F
for b in (1,2):
    for r in range(24):
        lhs=sum(F(2**(b*i+3*r),2**(3*i)) for i in range(r,24))
        assert lhs <= F(2**(b*r),1-F(1,2**(3-b)))
        assert sum(2**i for i in range(r+2))*2**r <= 4*2**(2*r)
# Isolated tail spikes have positive rescaled limsup but can pay finite log cost.
for m in range(1,17):
    assert sum(F(1,2**j) for j in range(1,m+1))<1
print('48 dyadic kernel tests, planar tail sums and geometric spike sums passed')
