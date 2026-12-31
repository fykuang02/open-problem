from fractions import Fraction as F
from math import comb
d,d2=F(23,100),F(17,200)
for R,z in ((F(317,100),F(120,317)),(F(3),F(11,15)**4),(F(27,8),F(104,135)**4)):
    a=1+z
    u=1-a**-3
    B=a**3/((R-1)*(1-d))
    def L(v,j):
        return (1-1/R)**(v-1)*sum(comb(v-2+i,i)*R**(-i) for i in range(j))
    M=max(L(3,1),L(4,2)/a,L(4,3)/a**2,a**-3)
    def U(l):
        return (1-d)/(1-d2)*M*B*u/a*sum(comb(l,k)*z**k*B**(k-1) for k in range(2,l+1))
    assert B*u<1 and U(2)<d2 and U(3)<d and U(4)<1
    print("R",R,"ceilings in millionths for Bu,U2,U3,U4:",
          *(-(-x*1000000//1) for x in [B*u,U(2),U(3),U(4)]))
for b,D in [(F(3),F(11,5)),(F(27,8),F(13,5))]:
    assert (F(6,5)/b)**3<=(D/b)**4
