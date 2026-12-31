"""Check parity cost and the scalar optimization using rational arithmetic."""
from fractions import Fraction as F
for i in range(101):
    r = F(i, 100)
    D = (8-(1-r)**2)/16
    K = 80+r
    assert min(abs(K-j) for j in range(75, 88, 2)) == 1-r
    for s in (F(j, 100) for j in range(50, 101)):
        assert s-s*s*(1-r)**2/4 >= D
    for j in range(1, 8):
        least = min(2*D*j*j+(q-j*K)**2/8 for q in range(75*j, 87*j+1)
                    if q % 2 == j % 2)
        assert least >= 1 and (j > 1 or least == 1)
    if i % 25 == 0:
        print("r", r, "D", D, "T", format(float(1024/(5*D))**(1/7), ".10f"))
