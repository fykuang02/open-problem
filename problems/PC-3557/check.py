from fractions import Fraction as F
for d in range(2,26):
    b = F(1,8*d*d)
    R = 1/(1+b)
    r = (1-F(1,d))/(1-2*(d-1)*b/(d+1))
    assert 0<r<1 and 0<R<1
    h = (d+1)*(1-(1-F(1,d))/r)
    assert h-2*(d-1)*b == 0
    assert h+2-2*(d-2)*b == 2+2*b
    cubic = sum(3*q*(1-q*q)/r**2 for q in [F(1)]+[-F(1,d)]*d)
    assert cubic == -3*(1-F(1,d*d))/r**2 < 0
    if d in (2,3,8,25):
        print('d, r, R, transverse, quadratic force',d,r,R,h+2-2*(d-2)*b,-cubic/2)
print('checked 2 through 25')
