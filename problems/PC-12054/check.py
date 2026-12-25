"""Small exact checks by symbolic polynomial identities. No finite cutoff enters the proof."""
from sympy import symbols,factor,cancel,Integer
x,y,w,P,s,t=symbols("x y w P s t")
v=x*y/w
def sympow(j,z):
 p,q=Integer(2),z
 for _ in range(abs(j)):p,q=q,z*q-P*p
 return p if j>=0 else p/P**(-j)
def div(j):
 return cancel((sympow(j,s)-sympow(j,t))/(s-t))
for j in range(-8,9):
 assert cancel(sympow(j,s).subs({s:x+y,P:x*y})-(x**j+y**j))==0
for m in range(1,9):
 assert cancel((div(m)-(-1)**m*div(-m)).subs(P,-1))==0
print("half-hierarchy cancellation checked through mode 8")
print("nearest-hopping divided difference",factor(div(1)+div(-1)))
for a,b in [(0,1),(-1,1),(2,3),(-3,-1),(0,-2),(-2,2)]:
 def B(i,j,k,l):
  r=l/j
  return (i**a+k**a)*(j**b+l**b)*r/(4*(1-r))
 kernel=B(x,y,w,v)-B(x,y,v,w)-B(y,x,w,v)+B(y,x,v,w)
 residue=cancel(-(x+y-w-v)*kernel/((x-y)*(w-v)))
 target=cancel((x**a*y**b-y**a*x**b)/(x-y))
 assert cancel(residue.subs(w,x)-target)==0
 print("wedge",a,b,"forward quotient / i =",factor(target))
print("six bilocal residues verified")
