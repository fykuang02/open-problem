from fractions import Fraction as F
A = (0,1,2,3,4,8,12,13)
B = (0,1,2,4,5,6,13,14)
def observe(s):
    pair = [sum((i+j)%24 in s for i in s) for j in range(24)]
    gaps = [y-x for x,y in zip(s,s[1:]+(24,))]
    free = [F(5,4)*g-1 for g in gaps]
    m2,m4 = [sum(t**k for t in free)/8 for k in (2,4)]
    p = F(sum((i+1)%24 not in s and (i+2)%24 not in s for i in s),8)
    q = F(sum((i+1)%24 in s and (i+2)%24 in s for i in s),8)
    assert pair[1]+pair[2] == 8 and p == q
    print('pairs', pair, 'gaps', gaps)
    print('m2, m4, peak at d=3, p, triplet',m2,m4,3*(F(3,5)*m4/m2**2-1),p,q)
    return pair,m2,m4,p
x,y = map(observe,(A,B))
assert x[:2] == y[:2] and x[2] > y[2] and 1/y[3]-1/x[3] == F(4,3)
