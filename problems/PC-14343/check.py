from math import comb,pi,exp,sqrt
from itertools import combinations
from scipy.integrate import quad
m,j=3,5
d=7
N=m*j
survive=sum(all(i>=d for i in E) for E in combinations(range(N),m))
assert survive==comb(N-d,m)
print("surviving masks",survive,"of",comb(N,m))
R,r=1.,.4
def T(u):return 2*(sqrt(R*R-u*u)-sqrt(max(0,r*r-u*u)))
def p(u):return 2*T(u)/(pi*(R*R-r*r))
def integ(f,a,b):return quad(f,a,b,epsabs=1e-12,epsrel=1e-12)[0]
plateau=integ(p,r,R)
assert abs(integ(p,0,r)+plateau-1)<1e-10
print("inner plateau %.8f"%plateau)
for inner in (True,False):
    b=(r if inner else R)/(R+r)
    slope=integ(lambda u:p(u)/(b*T(u)),0,r if inner else R)
    assert abs(slope-2/(pi*(R-r)))<1e-10
    for s in (.1,1.,4.,20.):
        f=lambda u:p(u)*exp(-s/(b*T(u)))
        y=integ(f,0,r)+(plateau if inner else integ(f,r,R))
        print("inner" if inner else "outer",s,"survival %.8f"%y)
