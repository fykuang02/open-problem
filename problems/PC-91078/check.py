import sympy as s
x,y,c=s.symbols("x y c",positive=True)
A=s.Function("A")
t=x/y
F=s.sqrt(y)*A(t)/c
op=c*(s.sqrt(y)*F.diff(x,2)+s.sqrt(x)*F.diff(y,2))
w=s.symbols("w",positive=True)
rhs=((1+w**s.Rational(5,2))*A(w).diff(w,2)+w**s.Rational(3,2)*A(w).diff(w)-s.sqrt(w)*A(w)/4)
assert s.simplify((op*y).subs(x,w*y)-rhs)==0
jump=c*s.sqrt(y)*(F.diff(x)-F.diff(y)).subs(x,y)
assert s.simplify(jump-2*A(w).diff(w).subs(w,1)+A(1)/2)==0
print("homogeneous equation and one-sided jump OK")
for lam in [1,19,341]:
    N=16
    p=[s.Integer(0)]*(N+1)
    p[N-1]=s.Integer(1)
    for i in range(N-1,0,-1):
        p[i-1]=2*p[i]-p[i+1]+s.Rational(lam*(1+(i*7)%9),N*N)*p[i]
    a=[(p[i]-p[i+1])*N/p[0] for i in range(N)]
    assert all(a[i]>=a[i+1]>=0 for i in range(N-1))
    assert all(sum(v*v for v in a[i:])/N<=s.Rational(N,i) for i in range(1,N))
print("3 nonuniform atomic strings, 45 interior slope-energy bounds OK")
# Exponents in powers of R for the amplitude comparison
q=s.Rational
B=q(11,6)
D=-q(27,2)
J=q(3,2)*B+D/2
assert J==-4 and q(3,2)*B+D<0
terms=[J,q(7,2)-3*B,-2,J/2,-q(3,2)*B]
assert max(terms)==-2 and -2/D==q(4,27)
print("error exponents",terms,"shape exponent",-2/D)
