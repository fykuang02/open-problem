from fractions import Fraction as F
import sympy as s
k=s.symbols("k",positive=True)
kc=s.log(1+s.sqrt(2))/2
dual=-s.log(s.tanh(k))/2
assert s.simplify(s.diff(dual,k).rewrite(s.exp).subs(k,kc))==-1
print("dual derivative at criticality = -1")
for m in (10,100,1000):
    lo=F(8,m)*sum(1-F(i+1,m)**2 for i in range(m-1))
    hi=F(8,m)*sum(1-F(max(0,i-1),m)**2 for i in range(m))
    assert lo<F(16,3)<hi and hi-lo<=F(16,m)
    print("subdivisions",m,"positive two-point action between",lo,"and",hi)
for d in range(101,114):
    r=d
    for j in range(1,9):
        r=2*r+2
        assert r==2**j*(d+2)-2
print("dyadic displacement accounting OK")
