from fractions import Fraction as F
from math import prod
from itertools import permutations
def fac(n):
    d={}
    j=2
    while n>1:
        while n%j==0:
            n//=j
            d[j]=d.get(j,0)+1
        j+=1
    return d
# Integral test unit 1+t^3+3t^5. Its logarithmic derivative coefficients.
a=[0]*220
for n in range(3,len(a)):
    a[n]=(3 if n==3 else 15 if n==5 else 0)-a[n-3]-(3*a[n-5] if n>=5 else 0)
for p in [5,7,11,13,17,19,23,29,37,61,71]:
    assert a[3*p]%p!=0
    j=next(j for j in range(p,3*p+1,p) if a[j])
    assert fac(j)[p]==1
print("12 first-multiple tests passed on an integral test unit")
# A minor for J1 coefficients of the Ising germ (degrees 3, 5, 6).
orders=[(1,2),(4,1),(6,2)]
coeff={3:3,5:15,6:-21}
terms={}
for idx in permutations(range(3)):
    c=(-1)**sum(i<j and idx[i]>idx[j] for i in range(3) for j in range(3))
    base=1
    for n,i in zip(coeff,idx):
        b,q=orders[i]
        c*=coeff[n]*n**(b-1)
        base*=n**q
    terms[base]=terms.get(base,0)+c
assert any(terms.values())
for L in range(9):
    v=sum(c*prod(p**(r*L) for p,r in fac(d).items()) for d,c in terms.items())
    assert (v==0)==(len(set(b+q*L for b,q in orders))<3)
print("jet minor at nine ray parameters, including the order collision, verified")
