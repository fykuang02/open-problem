"""Six-bond FPUT quartic and sextic projections, in exact radicals."""
from itertools import combinations_with_replacement as comb, product
from collections import Counter
from math import factorial,prod
import sympy as sy
w=[(sy.sqrt(6)-sy.sqrt(2))/2,sy.Integer(1),sy.sqrt(2),sy.sqrt(3),(sy.sqrt(6)+sy.sqrt(2))/2]
def coeff(mon):
    idx=[j%5+1 for j in mon]
    sm=sum(1 if t%24==0 else (-1 if t%12==0 else 0) for t in [sum(k*sign for k,sign in zip(idx,s)) for s in product((-1,1),repeat=4)])
    return sy.Rational(sm,16*prod(factorial(v) for v in Counter(mon).values()))
V={tuple(Counter(mon)[j] for j in range(10)):coeff(mon) for mon in comb(range(10),4) if coeff(mon)!=0}
def gap(mon):
    return sum(a*(mon[j]-mon[j+5]) for j,a in enumerate(w))
target=(2,0,2,0,0,0,0,0,0,2)
terms=[]
for i,c in V.items():
    for m in range(5):
        k=tuple(t-i[j]+(j%5==m) for j,t in enumerate(target))
        if k not in V: continue
        sym=i[m]*k[m+5]-i[m+5]*k[m]
        if not sym: continue
        assert sy.simplify(gap(k))!=0
        terms.append((m,c*V[k]*w[m]*sym/gap(k)/2))
print("Ordered sextic contractions",len(terms))
assert len(terms)==24
print([sy.radsimp(sy.S(0)+sum(t for j,t in terms if j==m)).simplify() for m in range(5)])
print('total',sy.radsimp(sum(t for j,t in terms)).simplify())
b=sy.radsimp(sum(t for j,t in terms)).simplify()
assert b==sy.Rational(-161,3328)
I=sy.symbols('x0:5')
Q=sum(coeff([j,j+5,k,k+5])*I[j]*I[k] for j in range(5) for k in range(j,5))
assert sy.expand(Q-sum(I)**2/8+(sum(x*x for x in I)+I[2]**2)/32+(I[0]*I[4]+I[1]*I[3])/8)==0
h=sy.Matrix([w[0],0,w[2],0,-w[4]])
curvature=sy.simplify((h.T*sy.hessian(Q,I)*h)[0])
print("Curvature",curvature)
assert curvature==-sy.S(1)/4
A=2*w[4]-w[0]
C=w[4]-2*w[0]
d=[A,-2*w[2],C]
assert sy.simplify(16*sum(h[j]*Q.diff(I[j]) for j in range(5))-sum(d[j]*I[2*j] for j in range(3)))==0
lam=sy.Symbol("lam")
eq=sum(v/(3+lam*v) for v in d)
root=sy.nsolve(eq,lam,.1,prec=50)
triple=[(1/(3+root*v)).evalf(40) for v in d]
assert min(triple)>0 and abs(sum(triple)-1)<1.e-36
assert abs(sum(v*x for v,x in zip(d,triple)).evalf(36))<1.e-34
star=prod(triple)
print("Maximizing triple",*(f"{float(v):.10f}" for v in triple))
print("Projected product",f"{float(star):.12f}")
print("Sharp excursion coefficient",f"{float(2*sy.sqrt(32*abs(b)*star)):.12f}")
