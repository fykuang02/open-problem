"""Exact checks of the branching and two-copy decomposition bounds."""
from fractions import Fraction as F
from itertools import product


for D in range(3, 25):
    star = F((D-2)**(D-2),(D-1)**(D-1))
    x = F(1,D-2)
    assert star*(1+x)**(D-1)==x
D = 6
star = F(4**4,5**5)
eps = F(1,1000)+F(2,10**6)
assert eps < star and 4*eps < (star-eps)**2
print("D=6 threshold",star,"AD diamond upper bound",eps)

# A single correlated three-site preparation, with two latent
# bits recorded by A,C, and their parity at B. The last three bits are
# observed after reset-to-zero admixture. Use one three-site gate.
R = F(1,40)
def table(mark):
    res={}
    for a,b,c in product(range(2), repeat=3):
        s=0
        for x,y in product(range(2),repeat=2):
            term=F(1,4)
            for z,v,w in zip(mark,(x,x^y,y),(a,b,c)):
                h=int(w==0)
                e=R*(int(v==w)-h)
                term*= dict(N=e+h,E=e,R=h)[z]
            s+=term
        res[a,b,c]=s
    return res
def defects(u,v):
    ans=[]
    for a,b,c in product(range(2),repeat=3):
        ans.append(sum((u[a,b,c]*v[x,b,y]-u[x,b,c]*v[a,b,y])
                       for x,y in product(range(2),repeat=2)))
    return ans
T=table("NNN")
ref=defects(T,T)
assert any(ref)
acc=[0]*8
for marks in product(("RR","ER","RE","EE"),repeat=3):
    if "RR" in (marks[0],marks[2]):
        continue
    U,V=[table(m) for m in zip(*marks)]
    acc=[a+b for a,b in zip(acc,defects(U,V))]
assert acc==ref
print("two-copy connected expansion exact, nonzero coefficients", sum(bool(x) for x in ref))
