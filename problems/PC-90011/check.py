"""Finite and rational checks for the two Born information bounds."""
from fractions import Fraction as Q
from itertools import product,combinations
from math import factorial
from collections import Counter
stationary=[Q(t,59) for t in (28,8,16,7)]
moved=[Q(0)]*4
for i,prob in enumerate(stationary):
    for w,p in [(0,Q(1,4)),(2,Q(1,2)),(3,Q(1,4))]:
        moved[max(0,w-i)]+=p*prob
assert moved==stationary
rate=Q(9,32)+Q(3,250)*sum(i*x for i,x in enumerate(stationary))
assert rate==Q(69303,236000)
print("p=1/2 increments",*[str(x) for x in stationary],"threshold",rate)
for n in range(1,9):
    independent=[I for m in range(n+1) for I in combinations(range(n),m)
                 if all(b>a+1 for a,b in zip(I,I[1:]))]
    for ws in product((0,2,3),repeat=n):
        a=b=0
        for w in ws:a,b=b,max(b,a+w)
        assert b==max(sum(ws[i]for i in I) for I in independent)
print("Path weights through length eight match exhaustive subsets.")
def moments(diag,r):
    s=Q(0)
    for word in product(range(4),repeat=r):
        prod=Q(1)
        for k,v in Counter(word).items():
            prod*=factorial(v)*diag[k]**v
        s+=prod*Q(factorial(3),factorial(r+3))
    return s
tested=0
for counts in product(range(7),repeat=4):
    if sum(counts)!=6:continue
    diag=[Q(4*i,6)-1 for i in counts]
    m2,m3=moments(diag,2),moments(diag,3)
    assert m2==sum(x*x for x in diag)/20
    assert m3==sum(x**3 for x in diag)/60
    assert m3<=2*m2/3
    for d in (1,2):
        purity=Q(16,25)
        gain=Q(4-d,15)*(1-purity)
        assert gain==Q(3*(4-d),125)
    tested+=1
print("Exact Haar second and third moments on",tested,"spectra.")
p=Q(1,2)
a=(2*p+p*p)/5
v=(2*a+a*a)/15
print("p=1/2 old and new deficit",p*v/2,(p/2+p*p/12)*v)
