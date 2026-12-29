"""Elementary margins in the dyadic spectral estimate."""
from fractions import Fraction as Q
N = 2**18
assert Q(8,3) + 10 + Q(10,6) < 15   # pi^2 < 10
assert Q(128*4,3*256) == Q(2,3)
assert Q(8*10,3*4096) < 1
assert Q(128**2,3*2**20)*Q(32,31) < Q(1,100)
assert Q(16,225)/Q(249,1000) < Q(3,10)
assert N * 2**1027 * Q(3,10)**768 < 1
# 2^(-1/2) > .707 and log 2 < .70
assert 2*707**2 < 1000**2
assert sum(Q(7,10)**k / d for k,d in enumerate((1,1,2,6,24))) > 2
lower = 8192*(Q(707,1000)-Q(1,256))/Q(7,10)
assert lower > 8000
I = (8000-1)*Q(249,1000)*Q(7,10)/Q(3201,100)
assert I > 35
assert Q(22,10)**2*Q(405,100)/35 < Q(3,4)
print('integral lower estimate', lower)
print('forced I exceeds',I)
print('new interval length / old', 32768//8192)
