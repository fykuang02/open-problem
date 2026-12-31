from fractions import Fraction as F
# Test the sign margins for the two radial brackets.
for n in range(3,103):
    e=F(1,n)
    assert 1-(1-e)**2-e>0
    assert 1-(1+e)**2+e<0
    assert (1+e)/(1-e)-1==2*e/(1-e)
print("100 rational tests of sign margins and axial normalization. No near-critical estimate tested.")
