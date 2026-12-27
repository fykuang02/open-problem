import sympy as s
u,x,t,d,a,h,g,J=s.symbols('u x t d a h g J',real=True)
Q=u*s.exp(-u*x)*((x+t)**2-2*(x+t)/u)
assert s.simplify(s.diff(Q,x)*s.exp(u*x)+((u*(x+t)-2)**2-2))==0
L=g*(1+t*d+t**2*d**2/2+t**3*d**3/6)+J*d**3/6
assert s.simplify(g*s.diff(s.log(L),d,3).subs(d,0)-J)==0
c=1+a*h
v=L.subs(d,c*(1+u*h)-1)
# Test operator at slope t+h*x on the dilated function.
G=c**2*s.diff(L,d,2)-2*(t+h*x)*c*s.diff(L,d)+(t+h*x)**2*L
W=s.expand(G.subs(d,c*(1+u*h)-1))
assert W.coeff(h,0)==0 and s.simplify(W.coeff(h,1)-J*(u+a))==0
print("support kernel, endpoint third derivative and dilated layer coefficient OK")
from math import log,sqrt
print("support upper using b < 5.635: %.9f"%(1+sqrt(2)+log(5.635)))
