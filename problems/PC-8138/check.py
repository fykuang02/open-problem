from fractions import Fraction as Q
from itertools import product
t,b,r=Q(51,200),Q(37,20),Q(2)
ratios=[t*b*b,r/b**2,r*(r+1)/b**3,(r+(r+1)*t*b)/b**2,
        2*t+t*t*b+t/b+t*t*b*b]
assert all(x<1 for x in ratios)
print("ratios at r=2:",*(str(x) for x in ratios))
for q in range(2,10):
    def K(a,b):return q*(a==b)-1
    for a,u,w in product(range(q),repeat=3):
        assert sum(K(x,a)*K(x,u) for x in range(q))==q*K(a,u)
        assert sum(K(x,a)*K(x,u)*K(x,w) for x in range(q))==q*(K(u,a)*K(w,a)-K(u,w))
        assert sum(K(x,a)**3 for x in range(q))==q*(q-1)*(q-2)
print("uniform color moments verified for q=2,...,9")
