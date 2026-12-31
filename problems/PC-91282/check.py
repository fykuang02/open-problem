import sympy as sy
from itertools import product
from fractions import Fraction as F

a,b,c,d,u=sy.symbols("a b c d u")
D2=(a-d-c*u)**2+(a/u-b)**2*(1-u*u)
assert sy.cancel(u**2*D2).subs(u,0)==a**2
assert sy.cancel(c*(a-d-c*u)-u*b*(a/u-b)-(c*(a-d)-c*c*u-b*a+b*b*u))==0
assert sy.simplify(D2.subs({d:0,c:b})-(a/u-b)**2)==0
count=0
for p in product(range(5),repeat=4):
    if sum(p)!=6:
        continue
    S={sum(x) for x in product(*[([0] if t==0 else [1] if t==4 else [0,1]) for t in p])}
    assert max(S)-min(S)==sum(0<t<4 for t in p)
    if S<={1,2}:
        assert sorted(p)==[0,0,2,4]
        count+=1
assert F(97,100)>F(200,697)+F(200,297)
assert F(14142,10000)**2<2
assert 4*F(14142,10000)-F(497,100)-F(2,16)>F(561,1000)
print("pole, tangent, alignment and dimer margins verified")
print("admissible endpoint-supported grid vectors",count)
