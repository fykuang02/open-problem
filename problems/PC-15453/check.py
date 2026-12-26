"""Exact square-lattice nonbacktracking endpoint counts. No floating-point decisions."""
from fractions import Fraction as F
from collections import Counter
g=F(3,20)
q=g*(1+g)**2
r=3*q
# tanh(3K)^2 for sinh^2 K = g
y=g/(1+g)
a=y*((3+y)/(1+3*y))**2
assert a<F(2,3)
print("terminal squared bound",a)
dp=Counter({(0,None):1})
bounds=[0]
for n in range(1,21):
    nxt=Counter()
    for (p,b),v in dp.items():
        for e in [1,-1,1j,-1j]:
            if p+e!=b:
                nxt[(p+e,p)]+=v
    dp=nxt
    counts=Counter()
    for (p,_),v in dp.items(): counts[p]+=v
    assert sum(counts.values())==4*3**(n-1)
    bounds.append(max(v for p,v in counts.items() if p!=0))
print('endpoint maxima',bounds[1:])
def tail(d): return F(4,3)*r**d/(1-r)
ratios=[]
for d in range(2,12):
    for m in range(1,3 if d==2 else 2):
        cap=m*g/(d+m*g)
        L=tail(21)+sum(bounds[k]*q**k for k in range(d,21,2))
        if d==2: L-=(2-m)*q*q
        ratio=(1+g)*L/cap
        print('distance %d paths-used %d ratio %.8f'%(d,m,float(ratio)))
        ratios.append(ratio)
ratios.append((1+g)*tail(12)*(12+g)/g)
assert (13+g)*r<12+g
assert max(ratios)<F(87,100)
print("all ratios < 87/100")
