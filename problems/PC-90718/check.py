from math import atan,pi
def mass(x,r):
 return (atan((x+r)*100)-atan((x-r)*100))/pi
def radius(n,x):
 a,b=0.,10.
 for _ in range(65):
  r=(a+b)/2
  if n*r*r*mass(x,r)>1:b=r
  else:a=r
 return (a+b)/2
for n in (1000,10000,100000):
 N=8000
 rr=[radius(n,-1+2*i/N) for i in range(N+1)]
 assert max(abs(x-y) for x,y in zip(rr,rr[1:]))<=2/N+1e-11
 s=sum(1/(n*x**3) for x in rr[:-1])*2/N
 assert 2/3*mass(0,1-max(rr))<s<1024/3*mass(0,1+max(rr))
 print('n, integrated radius proxy',n,round(s,7))
