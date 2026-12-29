from fractions import Fraction as F
ratio=F(359,205)
assert F(111010,100000)**12 < 2*ratio < F(111011,100000)**12
b=ratio/F(9,8)**12
assert F(1742,1000)<1/(1-b)<F(1743,1000)
def exp_bounds(t):
    assert 0<t<5
    term=s=F(1)
    for j in range(1,40):
        term*=t/j
        s+=term
    return s,s+term*t/40/(1-t/41)
for n in (43,172,344):
    lo,hi=exp_bounds(F(12*n,1000))
    if n==43:
        assert hi<2*ratio
        print(n,"finite second moment")
    else:
        assert lo>2*ratio
        print(n,"infinite second moment")
print("collision stretch threshold in (1.11010, 1.11011)")
print("weight tail index at stretch 9/8 in (1.742, 1.743)")
