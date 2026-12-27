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

v,y,z=s.symbols('v y z',positive=True)
tail=y**2*s.exp(-v*y)/v
kernel=s.exp(-v*y)*(y*y-2*y/v)
assert s.simplify(s.diff(tail,y)+kernel)==0
assert s.integrate(v**2*tail,(v,0,s.oo))==1
for k in range(8):
    profile=y**k/s.factorial(k)
    assert s.simplify(v**k*s.integrate(s.exp(-v*y)*profile,(y,0,s.oo))-1/v)==0
    test=v**k*s.exp(-v*y)
    assert s.simplify((s.diff(test,v)+z*test).subs(v,1)-(k+z-y)*s.exp(-y))==0
    assert s.diff(profile,y,k)==1
print("tail and dual mass normalization OK, profile and contact identities k=0,...,7 OK")
