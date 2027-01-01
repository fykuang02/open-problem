"""Coefficient check in the infinite-lattice Laurent algebra, before state averaging.
Coefficient units are 8 * 10^5. (dx,dy) denotes exp(i k dot d).
"""
from collections import defaultdict
l,b,h,r,s,t,w,f,g=-200494,153042,14208,48637,-96717,450,24349,27793,27544
P=100000
d=[(1,0),(-1,0),(0,1),(0,-1)]
origin=(0,0)
def add(u,v):return (u[0]+v[0],u[1]+v[1])
def neg(u):return (-u[0],-u[1])
def put(i,j,z,v):
    K[i,j,z]+=v
    if i!=j:K[j,i,neg(z)]+=v
K=defaultdict(int)
put(0,0,origin,-8*l)
put(1,1,origin,8*(8*P-l+w))
put(0,1,origin,8*b)
for i,z in enumerate(d):
    put(0,0,z,-16*P+2*w)
    put(1,1,z,-16*P-16*s-8*t)
    put(0,1,z,-16*P-8*s)
    put(i+2,i+2,origin,16*h)
    if i%2==0:put(i+2,i+3,neg(z),8*t)
    for a,v in enumerate([r,s]):
        put(a,i+2,origin,-8*h+(1-3*a)*w)
        put(a,i+2,z,8*v)
        put(a,i+2,add(z,z),-4*f)
        for j in range(4):
            if i//2!=j//2:put(a,i+2,add(z,d[j]),-4*g)
    for j in range(i+1,4):
        put(i+2,j+2,add(d[j],neg(z)),8*(f if i^1==j else g))
def mask(a,p):
    if a==0:return [(1,set()),(-1,{p})]
    if a==1:return [(1,{p})]
    return [(1,{add(p,d[a-2])})]
Z=defaultdict(int)
def term(z,S,x):Z[z,frozenset(S)]+=x
for (i,j,z),coeff in K.items():
    for v,X in mask(j,origin):
        for u,Y in mask(i,z):
            term(z,X|Y,v*u*coeff)
term(origin,set(),8*l)
term(origin,{origin},-8*(8*P+w))
for z in d:
    term(z,set(),16*P)
    for v,X in mask(0,origin):
        for u,Y in mask(0,z):term(z,X|Y,-2*w*v*u)
    term(origin,{z},-2*w)
    term(origin,{origin,z},6*w)
bad={k:v for k,v in Z.items() if v}
if bad:raise ArithmeticError(bad)
print('Checked',len(K),'Laurent entries and',len(Z),'normal words. Residual exactly zero.')
