"""Upper and lower certificates for the maximum of the minimum trimer loss."""
from pathlib import Path
import runpy
from fractions import Fraction as F

src=runpy.run_path(str(Path(__file__).with_name('certify_intensity.py')))
src['check_polynomials']()
q=src['Q']
box=src['box']
def losses(d):
    values=[F(0) for _ in range(3)]
    for i,j,m in src['SHIFTS']:
        den,*nums=[sum(c*i**a*(d+j)**b for a,b,c in poly) for poly in src['POLYS']]
        assert den>0
        for k in range(3):
            values[k]+=F(m*nums[k],8*den)
    return values

# Find one rational witness. Only the final inequalities are used.
a,b=F(0),F(1,4)
for step in range(52):
    x=(a+b)/2
    f=losses(x)
    if f[0]>f[1]:
        a=x
    else:
        b=x
print('p = 0, d =',x)
lo=F(508064929521,10**12)
hi=F(508064929522,10**12)
assert min(f)>lo
print('witness losses', [float(y) for y in f])

todo=[(p,d,1) for p in range(1,20,2) for d in range(1,20,2)]
count=0
depth=0
while todo:
    p,d,s=todo.pop()
    if p+d-2 >= 20*s:continue
    count+=1
    depth=max(depth,s.bit_length()-1)
    if F(box(p,d,s)[1],8*q)<hi:continue
    assert s<2**50
    todo.extend((2*p+i,2*d+j,2*s) for i in (-1,1) for j in (-1,1))
print('evaluated',count,'largest depth',depth)
print('certified strict bounds',lo,hi)
