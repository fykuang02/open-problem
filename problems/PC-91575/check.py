from fractions import Fraction as F
from math import log
for b in (F(1,2),F(1),F(2)):
    c=F(1,3)+(1-b)**2/b
    for n in (256,4096):
        low=0.
        for l in range(2,n//2+1,2):
            norm=l*(l*l-1)/3+float((1-b)**2/b)*(l-1)**2*l
            low+=2*norm/(l*l-1)**2
        print(b,n,"diagonal part less leading log %.6f"%(low-float(c)*log(n)))
for l in range(2,60):
    assert 6*sum(r*(l-r) for r in range(1,l))==l*(l*l-1)
    assert F(1,l-1)-F(1,l+1)==F(2,l*l-1)
    assert sum((l-1-2*r)**2 for r in range(l))==l*(l*l-1)//3
print("Laurent, partition and unitary hook sums pass")
