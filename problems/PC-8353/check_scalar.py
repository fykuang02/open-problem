"""Exact arithmetic for scalar.md. Optionally provide the path to gy.txt."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys

a = Q(2, 3)
N = 32
c = Q(1)
even_minus_odd = 2 / a
odd = Q(0)
for n in range(1, N+1):
    c *= (a + 1 - n) / n
    even_minus_odd -= c / (n - a/2)
    if n % 2:
        odd += c / (n - a/2)
odd += abs(c)*(N-a) / (a*(N+1-a/2))
combined = even_minus_odd + Q(2,5)*odd
assert odd < Q('1.0277')
assert combined < Q('2.4645')
margin = 3*Q('.844') - Q('2.4645')
ratio = margin / (Q('.6')*Q('1.0277'))
window = (margin - Q(27,20)*Q(22,7)**2/24**2) / (24*Q('.6'))
assert ratio > Q('.109') and window > Q('.003')
print('Upper certificates for integral B and integral (C+0.4 B), rounded')
print(f'{float(odd):.10f}  {float(combined):.10f}')
print('Lower certificates for filtered fraction and averaged norm, rounded')
print(f'{float(ratio):.10f}  {float(window):.10f}')
if len(sys.argv) == 1:
    print('No table supplied. Numerical shape comparison skipped.')
    sys.exit(0)
data = Path(sys.argv[1]).read_bytes()
digest = sha256(data).hexdigest()
print('gy.txt SHA-256', digest)
lines = data.decode('ascii').splitlines()
values = []
for i in range(17):
    x, g = map(Q, lines[2*i*i].split()[:2])
    assert x == Q(i*i,64)
    values.append(g)
err = Q(1,10**6)
mlo = (values[0]-err)/2
mhi = (values[0]+err)/2
bound = Q(0)
for i in range(1,17):
    x = Q(i*i,64)
    weight = Q(8,2*i-1)-(Q(8,2*i+1) if i < 16 else 0)
    bound += weight*(mlo + x - (values[i]+err)/2)
assert bound > 0 and bound**2/mhi > Q('.844')
print('Lower bound for shape statistic assuming entry errors <= 1e-6, rounded')
print(f'{float(bound**2/mhi):.10f}')
