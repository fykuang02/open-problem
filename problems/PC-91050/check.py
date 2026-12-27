from itertools import combinations
import math
from functools import lru_cache
# Every row approximates a true incoming functional at r*.
D=10**64
def p(r):
    a=0
    for i,b in enumerate([17,-138,831,-3148,831,-138,17]):
        a=a*r+b*D**i
    return a
l,h=D//6,D//5
assert p(l)>0>p(h)
while h-l>1:
    m=(l+h)//2
    if p(m)>0:l=m
    else:h=m
assert p(l)>0>p(l+1)
def det(x,y,z):
    a,b,c=x; d,e,f=y; g,h,i=z
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
seed=tuple(tuple(D*int(i==j) for j in range(3)) for i in range(3))
@lru_cache(None)
def extend(w):
    if not w:return seed,()
    u,r=extend(w[:-1])
    i=int(w[-1]); row=u[i]
    v=tuple(tuple(-l*x//D for x in row) if j==i else
           tuple(y+(D+l)*x//(2*D) for x,y in zip(row,z)) if abs(j-i)==1 else z for j,z in enumerate(u))
    return v,r+(row,)
tol=10**(3*64-35)
def excluded(w):
    if len(w)<4:return False
    _,r=extend(w)
    a,d=r[0],r[-1]
    for b,c in combinations(r[1:-1],2):
        t=det(b,c,d)
        if abs(t)<=tol:continue
        sg=1 if t>0 else -1
        if -sg*det(a,c,d)>tol and sg*det(a,b,d)>tol and -sg*det(a,b,c)>tol:return True
    return False
def core():
    short=set("00 11 22 020 202 01010 10101 12121 21212".split())
    S={""}
    for j in range(20):
        S={v for w in S for i in "012" if (v:=w+i)[1:] in S and v not in short and not excluded(v)}
    print("survivors",len(S))
    k=0
    while True:
        a={w[1:] for w in S}; b={w[:-1] for w in S}
        T={w for w in S if w[:-1] in a and w[1:] in b}
        if S==T:break
        k+=1
        S=T
    print("rounds",k,"core",len(S),sorted(S)[:4])
    assert S=={("0121"*6)[j:j+20] for j in range(4)}
core()
import sympy as sp
r,x=sp.symbols("r x")
a=(1+r)/2
F=sp.Matrix([[0,0,1],[0,1,0],[1,0,0]])@sp.Matrix([[1,a,0],[0,-r,0],[0,a,1]])@sp.Matrix([[-r,0,0],[a,1,0],[0,0,1]])
f=x**3-(1-r)**2*(x*x+x)/4+r*r
assert sp.expand(F.charpoly(x).as_expr()-f)==0
assert sp.cancel(256*sp.discriminant(f,x)/(1+r)**2)==17*r**6-138*r**5+831*r**4-3148*r**3+831*r**2-138*r+17
R=l/D
d=(1-R)**2/4
lam=(d+math.sqrt(d*d+3*d))/3
beta=-math.log(lam)
kappa=float((2*f.diff(r)/(x*x*f.diff(x,2))).subs({r:R,x:lam}))
nu=math.sqrt(kappa/beta**2-.25)
rho=math.exp(-math.pi/nu)
assert 0<lam<2*lam-d and (1+R)**2/4<lam+R
print("beta %.10f kappa %.10f nu %.10f C %.10f"%(beta,kappa,nu,2*(1-rho)/beta))
from scipy.integrate import solve_ivp
def first_zero(U,sigma):
    def rhs(s,y):
        offset=s-sigma*math.log(s*U)/U
        return (y[1],-kappa*y[0]/(beta*offset)**2)
    def zero(s,y):return y[0]
    zero.direction=-1
    zero.terminal=True
    sol=solve_ivp(rhs,(1.,.5*rho),(0.,-1.),rtol=2e-12,atol=1e-14,
                  method="DOP853",events=zero,max_step=.01)
    assert sol.success and len(sol.t_events[0])==1
    return U*sol.t_events[0][0]
for U in [500.,5000.,50000.]:
    assert abs(first_zero(U,0)/U-rho)<1e-10
    for sigma in (-1.,.25):
        err=first_zero(U,sigma)-rho*U-(1-rho)*sigma*math.log(U)
        assert abs(err)<2
print("six drift controls and three exact Euler zeros OK")
