from fractions import Fraction as F

# Check scale powers and the constants allowing iteration.
p = F(27,20)
assert p > 1 and 2*p*p < 4
assert F(235,10)/4 > 5
assert F(1,10)*100-1 >= 9
assert F(235,10)/4 * 9**2 > 5
for L in (1000, 10000, 100000):
    assert L//2+3*L//4-1 > F(11,10)*L
    assert L-3*L//4-1 >= L//5
    for q in (20, 31, 200, 1000):
        r = q*L
        steps = r//(10*L)
        assert r-5*L*steps >= r//2
        assert steps*L >= r//20
print('Scale, detuning, shifted-box and iteration inequalities passed.')
