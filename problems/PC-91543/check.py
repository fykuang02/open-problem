from fractions import Fraction as F
from math import factorial
pi = F(22, 7)
assert 24*pi < F("8.69")**2
expthird = sum(F(1, 3**k*factorial(k)) for k in range(6))
assert F("8.69")+F("6.12")/expthird < F("13.1")
assert 1 > (F("0.00072")*pi*F("13.1"))**2*F("2.719")**7
assert F("0.385")*64+F("6.25")*8 < 81
assert F("0.207")**2*9 > F("0.385")
assert (1+F(9, F("5.65")))**2 < 7 and F("5.65")**2<32
for s,b,l in [(".014",".184",".00325"),(".020",".208",".004")]:
    assert 4*F(s)/9<F(b)**3 and (F(b)+F(".207"))**2<48*F(l)
print("Entropy, drift and small variance tests passed")
for line in [".00072 .001 .086 53",".001 .0025 .0161 23",
             ".0025 .00325 .01129 11",".00325 .004 .014 9",".004 .0055 .020 7"]:
    L,U,s,k=map(F,line.split())
    d=F("8.5e-8")
    if U<=F(".00325"):
        assert U**3<2*d and s<=U+d/U**2
    assert 4/U-9/s>(9+k)**2
    assert F(1,32)+7/k**2<48*L
    print("passed",line)
assert F(".26")<48*F(".0055")
