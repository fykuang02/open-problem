import sympy as s
z,w,x,u,v=s.symbols("z w x u v")
a=1/(1-z**2)-w/z
X=a*(1+z**2)**2/(1-z**2)
def d(f):
    return s.diff(f,z)
A=d(1-a)/(1-a)
P=s.factor(2*X*(d(X)*d(A)-d(d(X))*A)+d(X)**2*A)
q=s.factor(-P.subs(w,z*(1/(1-z**2)-x))*z**3*(1-x)**2*(1-z**2)**8/(1+z**2)**3)
p=0
for (i,j),c in s.Poly(q,z,x).terms():
    assert i%2==0 and i<=14 and j<=4
    p+=c*u**(i//2)*(1+u)**(7-i//2)*v**j*(1+v)**(4-j)
p=p.expand()
M=[[p.coeff(u,i).coeff(v,k) for k in range(5)] for i in range(8)]
assert M==[[1,2,0,0,0],[11,19,-6,0,0],[51,100,103,90,0],
           [129,327,573,561,162],[192,628,1208,1204,432],
           [168,672,1288,1216,432],[80,368,688,592,192],[16,80,144,112,32]]
assert 4*M[0][1]*M[2][3]>M[1][2]**2
for row in M:
    print(*row)
print("log-concavity certificate passed")
